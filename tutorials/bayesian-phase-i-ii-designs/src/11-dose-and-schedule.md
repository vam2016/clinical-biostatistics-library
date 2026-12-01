# 第 11 章　剂量与给药方案的最优化

> “剂量回答给多少，方案回答怎么给、什么时候给。” —— 本章的核心问题

前几讲把治疗方案当作一个剂量（或一对剂量、一串周期剂量）。本章再打开一个维度：**给药方案**。同一个药、同一个总剂量，改成不同的给药时程，MTD、毒性和疗效都可能改变；临床试验若只在固定方案下找 MTD，再把方案搬到 Ⅱ 期去改，Ⅰ 期得到的“安全剂量”就不再安全。

第 11 章的三个例子分别是：同一核苷类似物的三个 MTD、吉西他滨 allo-SCT 试验的方案改动事故、以及美法仑 auto-SCT 骨髓瘤试验的（剂量，方案）联合优化。前两节处理三分结局，最后一节处理二维事件时间结局与效用曲面。

> 对应原书第 11 章，印刷页 223–244（PDF 238–259），译本 `chapter14.html`。本讲只覆盖第 11 章，不把第 12 章的退出问题合并进来。

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么“同一个药、同一个总剂量”在不同给药方案下可能有不同的 MTD，并区分**剂量**、**总剂量**、**剂量强度**与**给药方案**四个概念。
2. 复述吉西他滨异基因干细胞移植试验中方案改动导致严重皮肤毒性、试验中止的经过，并指出它暴露了什么设计缺陷。
3. 写出三分结局 $(N,E,T)$ 的两种参数化：$\alpha_{j,m}=g(\pi_{2,j,m})$ 与 $\beta_{j,m}=g(\pi_{1,j,m}+\pi_{2,j,m})$。
4. 解释 (11.1)–(11.2) 的动态借用模型：为什么 $\alpha_{j,m}$ 以同一方案下相邻低剂量为中心、$\sigma^2$ 控制剂量–方案交互、$\gamma>0$ 表示剂量效应。
5. 写出 (11.3) 的三分结局似然，并说明 probit 链接下 $\pi_0,\pi_1,\pi_2$ 与 $\Phi$ 的关系。
6. 解释 (11.4)/(11.5) 的两条可接受性门控、$\psi_E$ 与 $\psi_T$ 的含义，以及自适应截点 $p_k(n)$ 为什么随 $n$ 增大而变严。
7. 复述 11.2 的探索算法：为什么它优先在各方案内递增剂量，而不是一上来就全局选最大 $\psi_E$；什么时候停止并选什么。
8. 读懂 Table 11.1 与 11.2：给定真概率与可接受性界限，找出目标组合；区分“选中比例”“受治患者数”“不确定性试验比例”。
9. 说明事件时间结局下“递增”一词只在单一方案内有意义，为什么跨方案不能按总剂量排序。
10. 复述效用提炼五步，写出 (11.6) 的效用曲面，并说明 $b_2<0<b_1$、$b_2<-b_3<b_1$、$c_1,c_2>0$ 各自保证什么。
11. 写出参数化标准化剂量 (11.7)、广义 gamma 边际 (11.8)–(11.9)、FGM copula (11.11) 与似然 (11.10)，说明区间删失如何处理。
12. 区分设计 1（两阶段、方案内先探索）与设计 2（贪心、全局最大化），并能用 Table 11.5/11.6 比较它们与平衡设计的 $R_{select}$、$R_{treat}$。

## 先修检查

这一讲默认你已经掌握：

- **概率与分布**：probit/logit 链接、$\Phi$ 与 $\phi$、gamma 分布的形状/尺度参数、指数分布与生存函数。
- **贝叶斯层次模型**：条件先验、超参数、后验由“似然 × 先验”组成；第 3 章的诱导先验与 ESS。
- **效用与可接受性**：第 6–8 章的 $U(y)$、后验平均效用 $u(\rho,\mathcal D_n)$、$\Pr(\text{可接受}\mid\mathcal D_n)$ 门控。
- **自适应随机化（AR）**：在接近最优的动作间按效用比例随机化；第 2 讲与第 6–10 章反复使用。
- **事件时间与删失**：pdf、cdf、生存函数、风险函数、右删失与区间删失；第 5 章已建立。
- **copula 的基本想法**：先定边际，再用关联参数生成联合分布；不要求背 copula 族。

若缺少最后一项，只需记住：FGM copula 用
$$
C(u,v)=uv\{1+\zeta(1-u)(1-v)\},\qquad \zeta\in[-1,1]
$$
把两个边际 cdf $u=F_E$、$v=F_T$ 合成为一个联合 cdf；$\zeta=0$ 时独立。

---

## 11.0 本章地图

| 节 | 问题 | 关键工具 |
|---|---|---|
| 11.1 | 为什么“剂量–方案”必须一起优化？ | 三个 MTD 的例子、吉西他滨事故、FEC/舒尼替尼/达沙替尼 |
| 11.2 | 三分结局下怎样在 $J\times M$ 个组合中找目标？ | 动态借用模型 (11.1)–(11.3)、门控 (11.4)–(11.5)、算法、Table 11.1–11.2 |
| 11.3 | 疗效与毒性都是事件时间时怎么办？ | 效用曲面 (11.6)、伽马边际 (11.7)–(11.9)、FGM copula (11.11)、设计 1/2、Table 11.3–11.6 |

原书的叙述顺序是：先给临床动机（11.1），再给三分结局设计（11.2），最后给更复杂的事件时间设计（11.3）。教程保持这个顺序，但在每节后加“教学补充”，并把原书的符号/数值问题集中到问题 112–120。

**一句话主线**：
> 剂量回答“给多少”，给药方案回答“怎么给、什么时候给”；当两者都能改变结局时，最优解不再是一个剂量，而是一个**（剂量，方案）组合**，甚至是一套随数据更新的分配规则。

---

## 11.1 依赖于给药方案的效应

### 11.1.1 同一个药，三个不同的 MTD

Thall et al. (2013) 描述了一种治疗实体瘤的核苷类似物。它是 30 分钟输注给药，但按三种方案给药时，MTD 分别是：

| 给药方案 | 单次/分次剂量 | 总剂量 | 覆盖天数 | MTD（按该方案定义） | 总剂量/天数 |
|---|---:|---:|---:|---:|---:|
| 单次静脉推注 | 2100 mg/m² | 2100 mg/m² | 1 | 2100 mg/m² | 2100 |
| 每周一次，连续 3 周 | 1000 mg/m²/周 | 3000 mg/m² | 21 | 1000 mg/m²/周 | 142.9 |
| 第 1、3、5 周每周两次 | 300 mg/m²/次 | 1800 mg/m² | 35 | 300 mg/m²/次 | 51.4 |

这里的“MTD”不是同一个尺度：第一种是单次推注的剂量，第二种是每周剂量，第三种是单次剂量。三者不能直接比较“谁更毒”；它们说明的是**给药方案改变了剂量–毒性曲线的位置和形状**。如果只看总剂量，3000 mg/m² 的方案（每周 ×3）反而比 2100 mg/m² 的单次推注更能被耐受；如果只看单次剂量，300 mg/m² 的方案看起来“最低”，但它在 35 天内反复给药。

**教学补充：剂量强度的陷阱。** 表最后一列“总剂量/天数”只是一个粗糙的强度指标。它既不是每周期剂量，也不是曲线下面积，更不能替代 MTD。临床处方的“剂量”至少包含四个成分：单次剂量、给药间隔、总周期数、输注时长。任何一个改变，都可能改变毒性。

### 11.1.2 方案效应为什么常被忽略

传统 Ⅰ 期设计把“剂量”当作一维变量：$d_1<d_2<\cdots<d_J$，假设毒性随 $d$ 单调上升。这个假设在**固定方案**下通常成立；但一旦方案变动，剂量–毒性关系可能：

- **平移**：同一剂量在更密集的方案下更毒；
- **变斜率**：低剂量区差别小，高剂量区差别大；
- **反转**：更频繁、更低单次剂量的方案反而更安全（FEC 每周方案）；
- **只改疗效**：毒性相近，但疗效因暴露时长而改变（依托泊苷低浓度持续暴露）。

因此，“先找 MTD，再在 Ⅱ 期试疗效”的两阶段范式有一个隐含前提：**方案在 Ⅰ 期与 Ⅱ 期保持不变**。如果 Ⅱ 期为了疗效调整方案，Ⅰ 期找到的 MTD 就不再适用。这正是本章要解决的缺口。

### 11.1.3 吉西他滨 allo-SCT 试验：一次真实的事故

Thall (2010, §1.1) 描述了一项异基因干细胞移植（allo-SCT）的 Ⅰ 期试验。背景是：

1. 先用大剂量化疗/放疗的预处理方案摧毁患者骨髓，为供体细胞腾出空间；
2. 再输注 HLA 相合供体的造血干细胞，期望植入并重建无癌造血；
3. 预处理方案含静脉白消安、美法仑，再加研究药吉西他滨；
4. 标准药的剂量与方案固定，只找吉西他滨的最优剂量。

毒性定义是移植后 30 天内、累及重要器官的任何方案相关 4/5 级不良事件（排除 allo-SCT 常规事件）。吉西他滨有 10 个剂量（225–3675 mg/m²），用 CRM，目标毒性 $\pi_T^*=.10$。每个总剂量 $d$ 在第 $-8$ 天与 $-3$ 天各给 $d/2$。

前 24 例患者**没有观察到毒性**。研究者因此认为可以“在不增加毒性的前提下提高疗效”，把方案从
$$
(d/2,\ d/2)\quad\text{第 }(-8,-3)\text{ 天}
$$
改成
$$
(d/3,\ d/3,\ d/3)\quad\text{第 }(-8,-6,-3)\text{ 天}.
$$
新方案治疗的前两例出现了严重皮肤毒性，试验被叫停。后来重新设计：回到原来的 2 天方案，扩大剂量集合、把重度黏膜炎与皮肤毒性纳入毒性定义，并把 $\pi_T^*$ 从 .10 提高到 .15。

**这个案例的教训不是“研究者不小心”，而是设计没有把方案作为一个显式维度。** 前 24 例的“无毒性”是在旧方案下观察到的；它不能外推到新方案。若把方案 $m$ 也放进模型，新方案的最低剂量就不会继承旧方案的“安全”结论，而会从自己的先验/数据重新估计。

**教学补充：为什么前 24 例无毒性反而危险？** 因为 CRM 在无毒性时会持续升剂量；到第 24 例时，剂量可能已接近旧方案的 MTD。此时改变方案，等于在一个已经接近毒性边界的位置上换了一条更陡的曲线。统计上，这是“用旧方案的数据支持新方案的决策”，属于外推错误。

### 11.1.4 方案可以降低毒性，也可以提高或降低疗效

原书给了几组方向相反的真实例子：

- **FEC（氟尿嘧啶 + 表柔比星 + 环磷酰胺）**：把每 4 周一次拆成每周一次共四次，毒性降低（Blomqvist et al., 1993）。多柔比星在同一人群也有类似模式。
- **舒尼替尼**：治疗转移性肾细胞癌时，“用 2 周、停 1 周”比“用 4 周、停 2 周”更易耐受（Gyergyay et al., 2009）。
- **达沙替尼**：治疗 CP-CML 时，延长方案反而可能增加毒性（Shah et al., 2008）。
- **依托泊苷**：小细胞肺癌中，长时间低浓度暴露可能改善治疗比（Clark et al., 1994）。
- **FEC 的疗效**：同一项 Blomqvist 研究里，延长方案与更低疗效相关。

这些例子不能压成一条“越频繁越好”或“总剂量越低越好”的规则。它们只说明：**方案与剂量存在交互，且方向依药物而定**。因此模型必须允许方案效应非单调、甚至质性不同，而不能假设“方案 1 < 方案 2 < 方案 3”的天然顺序。

### 11.1.5 本章的两个设计问题

原书用两个不同的设计回答两类结局：

| 结局类型 | 设计来源 | 优化对象 | 主要难点 |
|---|---|---|---|
| 三分结局 $N/E/T$ | Guo et al. (2016) | $J\times M$ 个（剂量，方案）组合 | 每个方案有自己的剂量链；方案间无排序；早期数据少 |
| 疗效/毒性事件时间 | Thall et al. (2013) | 六个（剂量，方案）方案 | 二维连续结局、区间删失、效用曲面、设计 1/2 |

两者共享一个原则：**不要先把方案压成一个“总剂量”，再按总剂量排序**。方案是独立的决策维度。

### 交互演示：教程图 11-A　同一药物的三个 MTD

```html
<div class="viz" data-viz id="viz-11-sched">
  <div class="viz-head">
    <p class="viz-title">教程图 11-A（重画原书数值例）　同一核苷类似物的三个 MTD</p>
    <p class="viz-sub">三个柱子分别对应单次推注、每周一次连续三周、第 1/3/5 周每周两次。深色是 MTD（按各方案自身的剂量单位），浅色是该方案的总剂量。悬停/点击方案按钮查看剂量强度。数值取自原书 11.1 节，不是模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:330px">
        <label>给药方案</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-sched="0">单次推注</button>
          <button class="btn" data-sched="1">每周 ×3</button>
          <button class="btn" data-sched="2">第 1/3/5 周每周两次</button>
        </div>
      </div>
    </div>
    <div id="fig-11-sched" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-sched"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>MTD（该方案剂量单位）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2);opacity:.55"></span>总剂量</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-sched");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-sched");
    var names = ["单次推注", "每周 ×3", "第 1/3/5 周每周两次"];
    var mtd = [2100, 1000, 300];
    var total = [2100, 3000, 1800];
    var days = [1, 21, 35];
    var units = ["mg/m²（单次）", "mg/m²/周", "mg/m²/次"];
    var sel = 0;
    function draw() {
      var chart = new Chart(host, {
        height: 360, xDomain: [-.7, 2.7], yDomain: [0, 3600],
        xTickValues: [], yTicks: 6,
        xLabel: "给药方案", yLabel: "mg/m²",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 22, right: 20, bottom: 108, left: 78 }
      }).setScales([-.7,2.7], [0,3600]).axes();
      chart.text(chart.x(0), chart.y(-330), "推注", { anchor: "middle", size: 11 });
      chart.text(chart.x(1), chart.y(-330), "每周×3", { anchor: "middle", size: 11 });
      chart.text(chart.x(2), chart.y(-330), "周1/3/5", { anchor: "middle", size: 11 });
      for (var i = 0; i < 3; i++) {
        chart.rect(i - .32, 0, .26, mtd[i], { color: "var(--series-1)", opacity: i === sel ? .82 : .45 });
        chart.rect(i + .06, 0, .26, total[i], { color: "var(--series-2)", opacity: i === sel ? .64 : .30 });
        chart.text(chart.x(i - .19), chart.y(mtd[i] + 90), String(mtd[i]), { anchor: "middle", size: 10 });
        chart.text(chart.x(i + .19), chart.y(total[i] + 90), String(total[i]), { anchor: "middle", size: 10, color: "var(--ink-2)" });
      }
      var inten = total[sel] / days[sel];
      out.innerHTML = "<strong>" + names[sel] + "：MTD = " + mtd[sel] + " " + units[sel] + "，总剂量 = " +
        total[sel] + " mg/m²，覆盖 " + days[sel] + " 天，总剂量/天数 = " + inten.toFixed(1) +
        "。</strong><br><span class='muted'>三个 MTD 的单位不同：前两个是单次/每周剂量，第三个是单次剂量；不能直接按数字大小排序。数据取自原书 11.1 节。</span>";
    }
    var btns = document.querySelectorAll("#viz-11-sched [data-sched]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        sel = +b.getAttribute("data-sched");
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

---

## 11.2 三分结局：剂量–方案联合优化

### 11.2.1 从二分类到三分结局

第 4 章的 EffTox 用三分结局处理“疗效与毒性互斥”：

$$
Y=0\;(N:\ \text{无疗效且无毒}),\qquad
Y=1\;(E:\ \text{有疗效且无毒}),\qquad
Y=2\;(T:\ \text{有毒且无疗效}).
$$

设 $\pi_{y,j,m}=\Pr(Y=y\mid(j,m))$。三者满足
$$
\pi_{0,j,m}+\pi_{1,j,m}+\pi_{2,j,m}=1,
$$
所以只需建模两个。原书选择
$$
\alpha_{j,m}=g(\pi_{2,j,m}),\qquad
\beta_{j,m}=g(\pi_{1,j,m}+\pi_{2,j,m}),
$$
其中 $g$ 是 logit 或 probit。于是
$$
\pi_{2,j,m}=g^{-1}(\alpha_{j,m}),\qquad
\pi_{1,j,m}=g^{-1}(\beta_{j,m})-g^{-1}(\alpha_{j,m}),
$$
$$
\pi_{0,j,m}=1-g^{-1}(\beta_{j,m}).
$$

如果 $g=\Phi^{-1}$（probit），则
$$
\pi_2=\Phi(\alpha),\qquad
\pi_1=\Phi(\beta)-\Phi(\alpha),\qquad
\pi_0=1-\Phi(\beta).
$$
这三个式子在本讲会反复出现。它们的含义是：$\alpha$ 控制“有毒”的右尾，$\beta$ 控制“至少不是 N”的右尾；$\beta>\alpha$ 才有正的疗效概率。

**为什么不用“疗效边际 + 毒性边际 + 相关”？** 三分结局只有一个观测，三格概率之和为 1；用两个累积概率参数化，天然满足单纯形约束，计算也更稳。第 4 章已用过同样的技巧。

### 11.2.2 动态借用模型 (11.1)–(11.2)

设 $x_j$ 是标准化剂量（落在 $(0,1]$）。对每个方案 $m=1,\ldots,M$，模型假设
$$
\alpha_{j,m}\mid\alpha_{j-1,m},\gamma
\sim \mathcal N\!\left(\alpha_{j-1,m}+\gamma(x_j-x_{j-1}),\ \sigma^2\right),
\qquad j=2,\ldots,J,
\tag{11.1}
$$
$$
\alpha_{1,m}\sim\mathcal N(\alpha_{0,m},\sigma_0^2).
\tag{11.2}
$$

读法：

- **$\gamma>0$**：剂量越高，$\alpha$ 越大，毒性概率越高；这是“剂量效应”。
- **$\sigma^2$**：固定方差，不估计；控制相邻剂量之间的随机偏离。$\sigma^2$ 小 → 强借用、曲线更平滑；$\sigma^2$ 大 → 允许剂量–方案交互、曲线更灵活。
- **$\alpha_{0,m}$**：方案 $m$ 最低剂量的先验均值；$\sigma_0^2$ 是先验不确定性。
- 每个方案有自己的一条 $\alpha$ 链，链与链之间**没有排序约束**。这是与第 9 章“方案/剂量单调”模型的关键区别。

原书把 $\sigma^2$ 称为“调节参数”，因为 Ⅰ–Ⅱ 期样本量太小，估不准方差；用模拟校准到合意的运行特性。$\sigma^2$ 也控制了“剂量–方案交互”的大小：小 $\sigma^2$ 把方案差异压小，大 $\sigma^2$ 允许每个 $(j,m)$ 自己走。

**教学补充：为什么以相邻低剂量为中心，而不是以全局均值？** 因为同一方案内的剂量顺序是已知的：$d_1<d_2<\cdots$，剂量越高通常越毒。以 $\alpha_{j-1,m}+\gamma(x_j-x_{j-1})$ 为中心，相当于把“单调剂量效应”作为骨架，再允许 $\sigma^2$ 的随机偏离。方案之间则不假设顺序，所以每条链的起点 $\alpha_{0,m}$ 可以不同。

### 11.2.3 比例优势型结构

原书进一步假设
$$
\beta_{j,m}=\delta+\alpha_{j,m},\qquad \delta>0.
$$
由于 $\beta=g(\pi_1+\pi_2)=g\{\Pr(Y>0\mid(j,m))\}$，若 $g$ 是 logit，则这正是比例优势模型：$\Pr(Y>0)$ 的 logit 与 $\Pr(Y=2)$ 的 logit 相差常数 $\delta$。

$\delta>0$ 保证 $\beta>\alpha$，即 $\pi_1>0$。这个结构把“疗效”与“毒性”的相对优势压成一个参数：$\delta$ 越大，在同样毒性下疗效越高。若 $g$ 是 probit，计算上更方便：Albert–Chib 潜变量增广可以把 probit 写成正态潜变量阈值模型，用 Gibbs 抽样逐条件更新 $\alpha$。

**教学补充：$\delta$ 不是“疗效减去毒性”。** 它是两个累积概率的链接值之差，量纲依赖链接函数。logit 下 $\delta$ 是 log odds ratio；probit 下约等于正态分位点差。不要把它直接解释成概率差。

### 11.2.4 似然 (11.3) 与后验

设已治疗 $n$ 例，数据
$$
\mathcal D_n=\{y_1,(j_1,m_1),\ldots,y_n,(j_n,m_n)\}.
$$
记 $\alpha=\{\alpha_{j,m}\}$。似然为
$$
L(\mathcal D_n\mid\alpha,\delta)
=\prod_{i=1}^n
\Big[1-\Phi(\delta+\alpha_{j_i,m_i})\Big]^{I(y_i=0)}
\Big[\Phi(\delta+\alpha_{j_i,m_i})-\Phi(\alpha_{j_i,m_i})\Big]^{I(y_i=1)}
\Big[\Phi(\alpha_{j_i,m_i})\Big]^{I(y_i=2)}.
\tag{11.3}
$$

后验为
$$
f(\theta\mid\mathcal D_n)
\propto L(\mathcal D_n\mid\alpha,\delta)
\prod_{m=1}^M\left[
\phi(\alpha_{1,m};\alpha_{0,m},\sigma_0^2)
\prod_{j=2}^J\phi\{\alpha_{j,m};\alpha_{j-1,m}+\gamma(x_j-x_{j-1}),\sigma^2\}
\right]
f(\delta)f(\gamma),
$$
其中 $\theta=(\alpha,\delta,\gamma)$。先验常取
$$
\delta\sim\mathrm{Uniform}(0,U_\delta),\qquad
\gamma\sim\mathrm{Uniform}(0,U_\gamma).
$$

**读似然的三个指数**：$y=0$ 时贡献 $1-\Phi(\delta+\alpha)$；$y=1$ 时贡献 $\Phi(\delta+\alpha)-\Phi(\alpha)$；$y=2$ 时贡献 $\Phi(\alpha)$。三者和为 1，这是 probit 三分结局的直接结果。

### 11.2.5 可接受性门控 (11.4)–(11.5) 与自适应截点

设 $\underline\pi_E$ 是疗效下限，$\bar\pi_T$ 是毒性上限。原书对组合 $(j,m)$ 定义

$$
\psi_E(j,m)\equiv\Pr(\pi_{1,j,m}\ge \underline\pi_E\mid\mathcal D_n)>p_E(n),
\tag{11.4}
$$
$$
\psi_T(j,m)\equiv\Pr(\pi_{2,j,m}\le \bar\pi_T\mid\mathcal D_n)>p_T(n).
\tag{11.5}
$$

只有两条都通过，$(j,m)$ 才进入可接受集 $\mathcal A_n$。目标组合定义为：在 $\mathcal A_n$ 中 $\pi_{1,j,m}$ 最高的那个。

**注意 $\psi_E$ 不是 $\pi_1$。** 它是“疗效概率超过下限”的后验概率，是一个**证据强度**；$\pi_1$ 是疗效概率本身。原书在定义目标时用 $\pi_1$，在算法中却用 $\psi_E$ 来分配和选择（问题 116）。两者在数据充分时接近，但在小样本、后验分散时可能给出不同排序。

自适应截点：
$$
p_k(n)=p_{k,a}+\frac{n-N_0}{N-N_0}(p_{k,b}-p_{k,a}),
\qquad k=E,T,
$$
其中 $0<p_{k,a}<p_{k,b}<1$。$N_0$ 是首次应用门控的最小样本量，$N$ 是最大样本量。

- 试验开始时 $n=N_0$，$p_k=p_{k,a}$（宽松）；
- 随着 $n\to N$，$p_k\to p_{k,b}$（严格）；
- 对疗效门控，$p_E$ 越大，要求“$\pi_1\ge\underline\pi_E$”的后验证据越强；
- 对毒性门控，$p_T$ 越大，要求“$\pi_2\le\bar\pi_T$”的后验证据越强。

原书模拟取 $N=40$、$p_{k,a}=.05$、$p_{k,b}=.18$。若把 $N_0$ 取为 10（原书没有在正文给出该值，**这是教程的示意假设**），则 $p_k(10)=.05$、$p_k(20)=.0933$、$p_k(30)=.1367$、$p_k(40)=.18$。R 脚本第 4 节打印了这组数。

### 11.2.6 算法：先在各方案内把剂量走完

原书的算法如下（这是理解 11.2 的核心）：

1. **不跳级**：无论哪个方案，剂量递增时不能跳过尚未试过的剂量。
2. **起始**：每个方案 $m$ 都在最低剂量 $(1,m)$ 治疗一个队列。
3. 记 $h_m$ 为方案 $m$ 下已试过的最高剂量。
   - (a) 若所有 $h_m=J$，或所有方案的已试最高剂量都毒性不可接受，则下一队列在 $\mathcal A_n$ 中选 $\psi_E(j,m)$ 最大者。
   - (b) 若 $\mathcal A_n=\emptyset$，终止，不选任何组合。
   - (c) 若存在 $h_m<J$ 且其已试最高剂量安全，则把下一队列随机分配到 $(h_m+1,m)$，概率为
$$
\frac{\psi_E(h_m+1,m)}{\sum_{m'\in\mathcal B}\psi_E(h_m'+1,m')},
\qquad
\mathcal B=\{m:h_m<J\text{ 且毒性可接受}\}.
$$
4. 达到 $N$ 时终止，选 $\mathcal A_n$ 中 $\psi_E(j,m)$ 最大者为推荐组合。

**为什么这样设计？** 如果一开始就全局选 $\psi_E$ 最大的 $(j,m)$，某个方案可能因为早期随机波动被永久冷落，永远得不到剂量递增。算法把“各方案内探索剂量”放在高优先级：只要某个方案的最高已试剂量还安全、且未到顶，就继续在该方案内加量。只有所有方案都到顶或到毒，才做全局选择。这是一种“先保证每个方案都被公平地探索，再优化”的思路。

**与贪心设计的区别**：11.3 的设计 2 是纯贪心——每一步全局最大化 $u(j,m)$；设计 1 则分两阶段，第一阶段强制每个方案有最小样本量，第二阶段才全局优化。11.2 的算法更像“方案内贪心 + 全局兜底”。

### 11.2.7 γ-分泌酶抑制剂示例与 Table 11.1

原书的示例是一项 γ-分泌酶抑制剂单药试验，对象是难治性转移性或局部晚期实体瘤。设计参数：

- 4 个总剂量（每 21 天周期）：210、273、336、395 mg；
- 3 个方案：连续 3 天 + 休息 4 天；连续 7 天 + 休息 14 天；每日连续；
- 毒性：3/4 级非血液学毒性；持续 ≥7 天的 4 级中性粒细胞减少；发热性中性粒细胞减少和/或证实感染且 ANC<1.0×10⁹/L；4 级血小板减少或需输血小板；
- 疗效：RECIST 的 CR 或 PR；
- 界限：$\underline\pi_E=.30$、$\bar\pi_T=.20$（原书印成 $\bar\pi_E$，是符号笔误；见问题 112）；
- $N=40$，队列 2；$U_\delta=4$、$U_\gamma=8$；$\alpha_{0,1}=\alpha_{0,2}=\alpha_{0,3}=-1$；$\sigma_0^2=4$；$\sigma^2=.5$；$p_{k,a}=.05$、$p_{k,b}=.18$。

$\alpha_0=-1$ 的先验毒性概率：probit 下 $\Phi(-1)=.1587$，与原书“约 0.15”一致；logit 下 $1/(1+e)=.2689$，不一致。因此模拟实际用的是 probit 链接（问题 113）。

Table 11.1 的真概率如下（粗体为目标）：

<div class="table-wrap">
<table class="compact">
<caption>Table 11.1（原书）：各（剂量，方案）组合下（1）疗效且无毒性的真概率与（2）毒性的真概率；粗体为目标组合</caption>
<thead>
<tr><th rowspan="2">方案</th><th colspan="4">Pr(Eff and no Tox)</th><th colspan="4">Pr(Tox)</th></tr>
<tr><th>d1</th><th>d2</th><th>d3</th><th>d4</th><th>d1</th><th>d2</th><th>d3</th><th>d4</th></tr>
</thead>
<tbody>
<tr><td colspan="9"><strong>Scenario 1</strong></td></tr>
<tr><td>1</td><td>0.30</td><td>0.32</td><td><strong>0.53</strong></td><td>0.43</td><td>0.02</td><td>0.06</td><td><strong>0.10</strong></td><td>0.50</td></tr>
<tr><td>2</td><td>0.28</td><td>0.30</td><td>0.31</td><td>0.32</td><td>0.01</td><td>0.08</td><td>0.10</td><td>0.15</td></tr>
<tr><td>3</td><td>0.29</td><td>0.31</td><td>0.46</td><td>0.43</td><td>0.02</td><td>0.13</td><td>0.46</td><td>0.50</td></tr>
<tr><td colspan="9"><strong>Scenario 2</strong></td></tr>
<tr><td>1</td><td>0.18</td><td>0.23</td><td>0.24</td><td>0.27</td><td>0.01</td><td>0.01</td><td>0.02</td><td>0.02</td></tr>
<tr><td>2</td><td>0.24</td><td>0.27</td><td>0.33</td><td>0.40</td><td>0.01</td><td>0.01</td><td>0.02</td><td>0.03</td></tr>
<tr><td>3</td><td>0.33</td><td>0.40</td><td>0.44</td><td><strong>0.60</strong></td><td>0.01</td><td>0.02</td><td>0.03</td><td><strong>0.10</strong></td></tr>
<tr><td colspan="9"><strong>Scenario 3</strong></td></tr>
<tr><td>1</td><td>0.28</td><td>0.30</td><td>0.32</td><td><strong>0.52</strong></td><td>0.02</td><td>0.03</td><td>0.04</td><td><strong>0.12</strong></td></tr>
<tr><td>2</td><td>0.28</td><td>0.34</td><td>0.35</td><td>0.43</td><td>0.02</td><td>0.05</td><td>0.08</td><td>0.40</td></tr>
<tr><td>3</td><td>0.31</td><td>0.32</td><td><strong>0.52</strong></td><td>0.43</td><td>0.02</td><td>0.03</td><td><strong>0.12</strong></td><td>0.40</td></tr>
<tr><td colspan="9"><strong>Scenario 4</strong></td></tr>
<tr><td>1</td><td>0.30</td><td>0.33</td><td><strong>0.56</strong></td><td>0.54</td><td>0.01</td><td>0.02</td><td><strong>0.10</strong></td><td>0.40</td></tr>
<tr><td>2</td><td>0.30</td><td><strong>0.56</strong></td><td>0.50</td><td>0.49</td><td>0.02</td><td><strong>0.10</strong></td><td>0.42</td><td>0.46</td></tr>
<tr><td>3</td><td>0.48</td><td>0.49</td><td>0.46</td><td>0.42</td><td>0.45</td><td>0.46</td><td>0.50</td><td>0.54</td></tr>
</tbody>
</table>
</div>

**怎么读这张表**：

1. 先看毒性列：$\bar\pi_T=.20$，所以毒性 >.20 的组合不可接受。例如 Scenario 1 的 (d4,1) 毒性 .50、Scenario 3 的 (d4,2) .40、Scenario 4 的 (d3,3) 之后全部 .42–.54，都被排除。
2. 再看疗效列：$\underline\pi_E=.30$，所以疗效 <.30 的组合也不可接受。Scenario 1 的 (d2,2) .30 恰在边界；按“≥”可接受。
3. 在剩下的组合里，取疗效最高者：
   - S1：$(3,1)$，.53/.10；
   - S2：$(4,3)$，.60/.10；
   - S3：$(4,1)$ 与 $(3,3)$，都是 .52/.12；
   - S4：$(3,1)$ 与 $(2,2)$，都是 .56/.10。

R 脚本第 2 节用同样的门控自动找出这些目标，并打印每个可接受组合的选中比例。结果与粗体一致：S1 目标 $(3,1)$、S2 $(4,3)$、S3 $(4,1)$ 与 $(3,3)$、S4 $(3,1)$ 与 $(2,2)$。

**注意 Scenario 2**：所有毒性都 ≤.10，所以毒性门控不起作用；疗效最高的是 $(4,3)$ 的 .60，但它的毒性 .10 仍然可接受。这说明“高剂量 + 高疗效”并不自动被否，只要毒性在界限内。

### 11.2.8 Table 11.2：选中比例与受治患者数

<div class="table-wrap">
<table class="compact">
<caption>Table 11.2（原书）：各（剂量，方案）组合的选中比例（%）与平均受治患者数；粗体为目标组合</caption>
<thead>
<tr><th rowspan="2">方案</th><th colspan="4">Selection percentage</th><th colspan="4">Number of patients</th></tr>
<tr><th>d1</th><th>d2</th><th>d3</th><th>d4</th><th>d1</th><th>d2</th><th>d3</th><th>d4</th></tr>
</thead>
<tbody>
<tr><td colspan="9"><strong>Scenario 1</strong></td></tr>
<tr><td>1</td><td>0.3</td><td>4.6</td><td><strong>48.3</strong></td><td>3.2</td><td>2.0</td><td>2.0</td><td><strong>8.2</strong></td><td>2.8</td></tr>
<tr><td>2</td><td>0.0</td><td>1.5</td><td>4.3</td><td>8.7</td><td>2.0</td><td>2.2</td><td>2.9</td><td>3.1</td></tr>
<tr><td>3</td><td>0.9</td><td>19.2</td><td>5.3</td><td>0.5</td><td>2.2</td><td>5.2</td><td>4.4</td><td>1.7</td></tr>
<tr><td colspan="9"><strong>Scenario 2</strong></td></tr>
<tr><td>1</td><td>0.2</td><td>0.3</td><td>0.6</td><td>1.0</td><td>2.1</td><td>2.1</td><td>2.2</td><td>2.5</td></tr>
<tr><td>2</td><td>0.9</td><td>0.9</td><td>1.2</td><td>10.7</td><td>2.2</td><td>2.2</td><td>2.4</td><td>4.0</td></tr>
<tr><td>3</td><td>2.9</td><td>5.1</td><td>11.8</td><td><strong>63.6</strong></td><td>2.5</td><td>2.8</td><td>4.2</td><td><strong>10.8</strong></td></tr>
<tr><td colspan="9"><strong>Scenario 3</strong></td></tr>
<tr><td>1</td><td>0.1</td><td>0.3</td><td>3.0</td><td><strong>17.1</strong></td><td>2.0</td><td>2.1</td><td>2.6</td><td><strong>4.0</strong></td></tr>
<tr><td>2</td><td>0.1</td><td>1.1</td><td>16.6</td><td>7.9</td><td>2.0</td><td>2.3</td><td>4.5</td><td>3.8</td></tr>
<tr><td>3</td><td>0.1</td><td>1.9</td><td><strong>44.1</strong></td><td>6.8</td><td>2.0</td><td>2.6</td><td><strong>8.1</strong></td><td>3.7</td></tr>
<tr><td colspan="9"><strong>Scenario 4</strong></td></tr>
<tr><td>1</td><td>0.0</td><td>1.4</td><td><strong>39.1</strong></td><td>3.6</td><td>2.0</td><td>2.4</td><td><strong>8.4</strong></td><td>2.8</td></tr>
<tr><td>2</td><td>0.4</td><td><strong>45.0</strong></td><td>5.6</td><td>0.1</td><td>2.2</td><td><strong>9.1</strong></td><td>5.0</td><td>1.6</td></tr>
<tr><td>3</td><td>2.9</td><td>1.4</td><td>0.2</td><td>0.1</td><td>3.0</td><td>2.4</td><td>0.9</td><td>0.3</td></tr>
</tbody>
</table>
</div>

**关键读数**：

- S1 目标 $(3,1)$：选中 48.3%，平均 8.2 例；这是全表最高的受治患者数。
- S2 目标 $(4,3)$：选中 63.6%，平均 10.8 例；它也是全表最高的受治患者数。
- S3 两个目标 $(4,1)$ 与 $(3,3)$：17.1% 与 44.1%，平均 4.0 与 8.1 例；受治患者数最高的是 $(3,3)$，是一个目标。
- S4 两个目标 $(3,1)$ 与 $(2,2)$：39.1% 与 45.0%，合计 84.1%；平均 8.4 与 9.1 例；后者的受治患者数更高。

原书说“受治患者数最高的组合总是最优组合”。在 S3 与 S4 里，最高者只是**多个目标之一**，不是唯一目标；这不矛盾。

**表内合计不是 100%**：S1 的选中比例合计 96.8%，S2 99.2%，S3 99.1%，S4 99.8%。缺失的部分包含：
1. 选中了非目标组合的试验；
2. 因 $\mathcal A_n=\emptyset$ 提前停止、没有选任何组合的“不确定性试验”。

原书说“不确定性试验的比例 <3%”，但 Table 11.2 只给出非目标组合的选中比例，无法把“选了非目标”与“没选”拆开。因此不能从 100−96.8=3.2% 直接断言“不确定性比例 3.2%”。这是报表口径问题（问题 115），不是设计错误。

### 11.2.9 运行特性怎么读

1. **目标选中比例越高越好**，但不是唯一指标：试验中患者是否被分配到高疗效/低毒性组合更重要。
2. **受治患者数**反映分配行为：好的设计会把患者集中到目标附近；如果一个组合选中率高但受治患者少，说明它只在最后被选中，患者并未受益。
3. **不确定性试验比例**是安全性/决策失败指标：若 $\mathcal A_n$ 经常为空，试验会频繁无结论。
4. **方案间的选中比例**要看是否被某个方案“垄断”。如果所有患者都被分到方案 3，而方案 1 从未被充分探索，算法就失败了；本设计的步骤 2–3(c) 正是为防止这一点。

### 交互演示：教程图 11-B　动态借用与三分结局概率

```html
<div class="viz" data-viz id="viz-11-borrow">
  <div class="viz-head">
    <p class="viz-title">教程图 11-B（教学构造）　α 链、β=δ+α 与三分结局概率</p>
    <p class="viz-sub">这是 (11.1)–(11.2) 的确定性示意：忽略随机偏离，α_j 从 α_0 出发，每升一档加 γ(x_j−x_{j−1})；β=δ+α。拖动 γ 与 δ，观察 α/β 线和 probit 概率 π2、π1 如何变化。参数不是原书模拟的后验，教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="g-11">剂量效应 γ <output id="g-11-out">3.0</output></label>
        <input type="range" id="g-11" min="0" max="10" step="0.5" value="3">
      </div>
      <div class="ctl">
        <label for="d-11">疗效优势 δ <output id="d-11-out">1.5</output></label>
        <input type="range" id="d-11" min="0.2" max="3" step="0.1" value="1.5">
      </div>
    </div>
    <div id="fig-11-borrow" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-borrow"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>α_j（毒性链接）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>β_j=δ+α_j（非 N 链接）</span>

    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-borrow");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-borrow");
    var gIn = document.getElementById("g-11"), gOut = document.getElementById("g-11-out");
    var dIn = document.getElementById("d-11"), dOut = document.getElementById("d-11-out");
    var xd = [210, 273, 336, 395];
    function Phi(z) {
      var t = 1 / (1 + 0.2316419 * Math.abs(z));
      var d = 0.3989423 * Math.exp(-z * z / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return z > 0 ? 1 - p : p;
    }
    function draw() {
      var g = +gIn.value, delta = +dIn.value;
      gOut.value = g.toFixed(1); dOut.value = delta.toFixed(1);
      var xs = xd.map(function (v) { return v / 395; });
      var alpha = xs.map(function (x) { return -1 + g * (x - xs[0]); });
      var beta = alpha.map(function (a) { return delta + a; });
      var yMin = Math.min(-1.5, Math.min.apply(null, alpha) - .3);
      var yMax = Math.max(4, Math.max.apply(null, beta) + .8);
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 4.5], yDomain: [yMin, yMax],
        xTickValues: [1,2,3,4], yTicks: 6,
        xLabel: "剂量档（1 = 210，2 = 273，3 = 336，4 = 395 mg）", yLabel: "链接值",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return v.toFixed(1); },
        margin: { top: 22, right: 24, bottom: 48, left: 74 }
      }).setScales([0.5,4.5], [yMin,yMax]).axes();
      chart.hline(0, { label: "0", dash: "4 3" });
      chart.line(alpha.map(function (a, i) { return [i+1, a]; }), { color: "var(--series-1)", width: 2.2 });
      chart.line(beta.map(function (b, i) { return [i+1, b]; }), { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.dots(alpha.map(function (a, i) { return [i+1, a]; }), { color: "var(--series-1)", r: 3.5 });
      chart.dots(beta.map(function (b, i) { return [i+1, b]; }), { color: "var(--series-2)", r: 3.5 });
      for (var i = 0; i < 4; i++) {
        chart.text(chart.x(i+1), chart.y(alpha[i]) - 9, "α=" + alpha[i].toFixed(2), { anchor: "middle", size: 9, color: "var(--series-1)" });
        chart.text(chart.x(i+1), chart.y(beta[i]) + 13, "β=" + beta[i].toFixed(2), { anchor: "middle", size: 9, color: "var(--series-2)" });
      }
      var p2 = alpha.map(Phi);
      var p1 = alpha.map(function (a, i) { return Phi(beta[i]) - Phi(a); });
      var best = 0;
      for (var j = 1; j < 4; j++) if (p1[j] > p1[best]) best = j;
      out.innerHTML = "<strong>α 链：</strong>" + alpha.map(function (a) { return a.toFixed(2); }).join(" → ") +
        "；<strong>π2（毒性）</strong>：" + p2.map(function (v) { return v.toFixed(2); }).join(", ") +
        "；<strong>π1（疗效且无毒）</strong>：" + p1.map(function (v) { return v.toFixed(2); }).join(", ") +
        "。本示意中 π1 最高的档是第 " + (best + 1) + " 档（" + p1[best].toFixed(2) +
        "）。<br><span class='muted'>α_0=−1、x_j=d_j/395；忽略 (11.1) 的随机项，所以这是模型骨架，不是后验样本。probit 链接下 π2=Φ(α)、π1=Φ(β)−Φ(α)、π0=1−Φ(β)。</span>";
    }
    gIn.addEventListener("input", draw); dIn.addEventListener("input", draw); draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 交互演示：教程图 11-C　Table 11.1/11.2 的情景浏览器

```html
<div class="viz" data-viz id="viz-11-grid">
  <div class="viz-head">
    <p class="viz-title">教程图 11-C（重画 Table 11.1/11.2）　剂量–方案网格与目标</p>
    <p class="viz-sub">每格是一个（剂量，方案）组合，行是方案 1–3、列是剂量 1–4。格内可切换显示真疗效/真毒性、选中比例或受治患者数。粗框是目标组合；蓝色表示两条门控都通过，粉色表示毒性超限，灰色表示疗效不足。数值全部转录自原书 Table 11.1/11.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-scen="0">S1</button>
          <button class="btn" data-scen="1">S2</button>
          <button class="btn" data-scen="2">S3</button>
          <button class="btn" data-scen="3">S4</button>
        </div>
      </div>
      <div class="ctl" style="min-width:250px">
        <label>显示</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-mode="prob">真概率</button>
          <button class="btn" data-mode="sel">选中 %</button>
          <button class="btn" data-mode="pat">患者数</button>
        </div>
      </div>
    </div>
    <div id="fig-11-grid" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-grid"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>可接受</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>毒性 &gt; .20</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2)"></span>疗效 &lt; .30</span>
      <span class="item"><span class="swatch" style="background:var(--ink)"></span>目标粗框</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-grid");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-grid");
    var E = [
      [[.30,.32,.53,.43],[.28,.30,.31,.32],[.29,.31,.46,.43]],
      [[.18,.23,.24,.27],[.24,.27,.33,.40],[.33,.40,.44,.60]],
      [[.28,.30,.32,.52],[.28,.34,.35,.43],[.31,.32,.52,.43]],
      [[.30,.33,.56,.54],[.30,.56,.50,.49],[.48,.49,.46,.42]]
    ];
    var T = [
      [[.02,.06,.10,.50],[.01,.08,.10,.15],[.02,.13,.46,.50]],
      [[.01,.01,.02,.02],[.01,.01,.02,.03],[.01,.02,.03,.10]],
      [[.02,.03,.04,.12],[.02,.05,.08,.40],[.02,.03,.12,.40]],
      [[.01,.02,.10,.40],[.02,.10,.42,.46],[.45,.46,.50,.54]]
    ];
    var SEL = [
      [[.3,4.6,48.3,3.2],[0,1.5,4.3,8.7],[.9,19.2,5.3,.5]],
      [[.2,.3,.6,1],[.9,.9,1.2,10.7],[2.9,5.1,11.8,63.6]],
      [[.1,.3,3,17.1],[.1,1.1,16.6,7.9],[.1,1.9,44.1,6.8]],
      [[0,1.4,39.1,3.6],[.4,45,5.6,.1],[2.9,1.4,.2,.1]]
    ];
    var PAT = [
      [[2,2,8.2,2.8],[2,2.2,2.9,3.1],[2.2,5.2,4.4,1.7]],
      [[2.1,2.1,2.2,2.5],[2.2,2.2,2.4,4],[2.5,2.8,4.2,10.8]],
      [[2,2.1,2.6,4],[2,2.3,4.5,3.8],[2,2.6,8.1,3.7]],
      [[2,2.4,8.4,2.8],[2.2,9.1,5,1.6],[3,2.4,.9,.3]]
    ];
    var scen = 0, mode = "prob";
    function targets() {
      var best = -1, list = [];
      for (var m = 0; m < 3; m++) for (var d = 0; d < 4; d++) {
        var e = E[scen][m][d], t = T[scen][m][d];
        if (e >= .30 && t <= .20) {
          if (e > best + 1e-9) { best = e; list = [[m,d]]; }
          else if (Math.abs(e - best) < 1e-9) list.push([m,d]);
        }
      }
      return list;
    }
    function draw() {
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 4.5], yDomain: [0.5, 3.5],
        xTickValues: [1,2,3,4], yTickValues: [],
        xLabel: "剂量 d",
        xFormat: function (v) { return String(v); },
        margin: { top: 20, right: 20, bottom: 46, left: 64 }
      }).setScales([0.5,4.5], [0.5,3.5]).axes();
      var tgt = targets();
      for (var m = 0; m < 3; m++) {
        var yy = 3 - m;
        chart.text(56, chart.y(yy), "方案 " + (m + 1), { anchor: "end", size: 10.5, color: "var(--ink-2)" });
        for (var d = 0; d < 4; d++) {
          var e = E[scen][m][d], t = T[scen][m][d];
          var col, op;
          if (t > .20) { col = "var(--series-5)"; op = .42; }
          else if (e < .30) { col = "var(--surface-2)"; op = .85; }
          else { col = "var(--series-1)"; op = .20 + .45 * Math.min(1, (e - .30) / .30); }
          chart.rect(d + .6, yy - .41, .80, .82, { color: col, opacity: op, stroke: "var(--line)", strokeWidth: .6 });
          var txt;
          if (mode === "prob") txt = "E " + e.toFixed(2) + "\nT " + t.toFixed(2);
          else if (mode === "sel") txt = SEL[scen][m][d].toFixed(1) + "%";
          else txt = PAT[scen][m][d].toFixed(1) + " 人";
          var lines = txt.split("\n");
          for (var k = 0; k < lines.length; k++) {
            chart.text(chart.x(d + 1), chart.y(yy) + (k - (lines.length - 1) / 2) * 11, lines[k],
              { anchor: "middle", size: 9, color: "var(--ink)" });
          }
          var isT = tgt.some(function (z) { return z[0] === m && z[1] === d; });
          if (isT) chart.rect(d + .58, yy - .43, .84, .86, { color: "transparent", opacity: 1, stroke: "var(--ink)", strokeWidth: 3.5, radius: 2 });
        }
      }
      var tl = tgt.map(function (z) { return "(d" + (z[1]+1) + ",m" + (z[0]+1) + ")"; }).join(" 与 ");
      var sv = tgt.map(function (z) { return SEL[scen][z[0]][z[1]].toFixed(1) + "%"; }).join(" / ");
      var pv = tgt.map(function (z) { return PAT[scen][z[0]][z[1]].toFixed(1); }).join(" / ");
      out.innerHTML = "<strong>情景 " + (scen+1) + " 的目标：</strong>" + tl +
        "；目标选中比例 " + sv + "，平均受治 " + pv + " 例。当前显示：" +
        (mode === "prob" ? "真疗效 E / 真毒性 T" : mode === "sel" ? "选中比例 %" : "平均受治患者数") +
        "。<br><span class='muted'>两条门控：E ≥ .30 且 T ≤ .20。S3 与 S4 各有两个目标；S4 两目标选中比例合计 84.1%。数据转录自原书 Table 11.1/11.2。</span>";
    }
    var sb = document.querySelectorAll("#viz-11-grid [data-scen]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var mb = document.querySelectorAll("#viz-11-grid [data-mode]");
    Array.prototype.forEach.call(mb, function (b) {
      b.addEventListener("click", function () {
        mode = b.getAttribute("data-mode");
        Array.prototype.forEach.call(mb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 11.3 事件时间结局：auto-SCT 多发性骨髓瘤试验

### 11.3.1 临床背景与六个方案

Thall et al. (2013) 的设计从一个多发性骨髓瘤（MM）自体干细胞移植（auto-SCT）试验开始。auto-SCT 的流程是：

1. 采集患者自身的造血干细胞并冷冻保存；
2. 用预处理方案清除骨髓、杀灭癌细胞；
3. 回输冻存的干细胞，期望植入并恢复造血与免疫；
4. 因为没有供体细胞，所以没有移植物抗宿主病（GVHD）风险。

美法仑（melphalan）是常用的烷化剂预处理药。试验要回答：老年 MM 患者中，美法仑的**总剂量**与**给药日程**怎样组合最好？总剂量为
$$
d=140,\ 180,\ 200\ \mathrm{mg/m^2},
$$
方案有两种：

- **1 天方案**：移植前第 $-2$ 天一次 30 分钟推注，剂量 $d$；
- **2 天方案**：第 $-3$ 天与第 $-2$ 天各推注 $d/2$。

为方便，原书把给药日 $(-3,-2)$ 变换成 $(0,1)$，移植在第 3 天（首次给药后第 3 天）。六个方案是
$$
\rho_1=\{140,1\},\quad \rho_2=\{180,1\},\quad \rho_3=\{200,1\},
$$
$$
\rho_4=\{140,(0,1)\},\quad \rho_5=\{180,(0,1)\},\quad \rho_6=\{200,(0,1)\}.
$$

毒性定义为重度（3/4 级）胃肠道毒性或腹泻、移植物失败、或方案相关死亡。疗效在 MM 中要同时满足三条（依据尿/血清免疫固定电泳）：

1. 骨髓正常（骨髓瘤细胞 <5%）；
2. 骨 X 线无新发溶骨性病变；
3. 连续两次检测均无 $\beta_2$ 微球蛋白（MM 的单克隆蛋白）。

疗效在移植后第 1、3、6、9、12 个月评估一次，因此 $Y_E$ 是**区间删失**的；毒性 $Y_T$ 连续观察。这个随访结构直接决定了后面的似然：不能用“事件时间已知”的简化公式，必须把 $Y_E\in A_l$ 的区间概率算进去。

### 11.3.2 为什么“递增”只在方案内有意义

记六个方案集合
$$
\mathcal R_1=\{\rho_1,\rho_2,\rho_3\}\quad\text{（1 天方案）},\qquad
\mathcal R_2=\{\rho_4,\rho_5,\rho_6\}\quad\text{（2 天方案）}.
$$
在每个方案内部，剂量 $140<180<200$ 有自然顺序，毒性与疗效都随 $d$ 增大而增大；所以“递增/降档”在 $\mathcal R_1$ 或 $\mathcal R_2$ 内部有意义。

但在整个 $\mathcal R=\mathcal R_1\cup\mathcal R_2$ 内，**没有明显排序**：

- $\rho_1=\{140,1\}$ 与 $\rho_4=\{140,(0,1)\}$ 总剂量相同，但 1 天还是 2 天更毒、更有效，未知；
- $\rho_1$ 的总剂量 140 小于 $\rho_5$ 的 180，但 2 天方案可能因给药方式而更毒或更有效，不能仅凭总剂量说 $\rho_5$ 一定更“强”。

因此，设计不能简单地说“从 $\rho_1$ 递增到 $\rho_5$”。它必须在每个方案内走剂量阶梯，再跨方案比较。这是 11.3 与 11.2 的共同难点，也是设计 1 要分两阶段的原因。

### 11.3.3 效用提炼五步

第 6–8 章的效用是针对离散结局表；这里 $Y=(Y_E,Y_T)$ 是二维连续时间，不能直接填一张有限表。原书用“离散化 + 回归拟合”得到连续效用曲面：

**步骤 1**：确定一个有限矩形 $[0,\bar t_{E,\max}]\times[0,\bar t_{T,\max}]$，使 $(Y_E,Y_T)$ 很可能落在其中。本例 $\bar t_{E,\max}=\bar t_{T,\max}=12$ 个月。

**步骤 2**：请医生把 $[0,\bar t_{E,\max}]$ 和 $[0,\bar t_{T,\max}]$ 各自划分成子区间；两组子区间形成一个子矩形网格，覆盖所有可能的 $(y_E,y_T)$。

**步骤 3**：对每个子矩形提炼一个数值效用 $U^{(e)}$，并满足单调约束：
$$
\text{效用随 }y_E\text{ 增大而减小},\qquad
\text{效用随 }y_T\text{ 增大而增大}.
$$
前者表示“疗效来得越快越好”；后者表示“毒性来得越晚越好”。

**步骤 4**：建立 $U(y)$ 关于 $y$ 的回归模型。

**步骤 5**：以各子矩形中点为预测子、提炼效用 $U^{(e)}$ 为响应，拟合模型，得到 $\hat U(y)$，用于试验决策；把拟合曲面画给医生看，迭代到可接受为止。

**教学补充：为什么“毒性越晚越好”而不是“毒性越小越好”？** 因为这里 $Y_T$ 是**事件时间**，不是毒性等级。毒性事件在 12 个月内发生得越晚，患者暴露于无毒性状态的时间越长；若一直没发生，则右删失。效用把“晚发生”当作更好，这与“毒性概率低”不是同一个概念。若医生认为“晚发生但最终发生”仍很糟，需要调整 $U^{(e)}$ 或改用毒性概率模型。

### 11.3.4 参数化效用曲面 (11.6)

原书假设
$$
U(y\mid b_1,b_2,c_1,c_2)
=100\,\frac{b_1e^{-c_1y_E}+b_2e^{-c_2y_T}+b_3e^{-c_1y_E-c_2y_T}-U_{\min}}{U_{\max}-U_{\min}}.
\tag{11.6}
$$
其中
$$
U^o(y_E,y_T)=b_1e^{-c_1y_E}+b_2e^{-c_2y_T}+b_3e^{-c_1y_E-c_2y_T},
$$
$$
U_{\max}=U^o(y_{E,\min},y_{T,\max}),\qquad
U_{\min}=U^o(y_{E,\max},y_{T,\min}).
$$
原书在这里把 $y_{E,\min}$ 印成 $y_{R,\min}$，是笔误（问题 114）。

约束：
$$
c_1,c_2>0,\qquad b_2<0<b_1,\qquad b_2<-b_3<b_1.
$$
它们保证 $U$ 对 $y_E$ 单调不增、对 $y_T$ 单调不减：

- 对 $y_E$ 求偏导：$-c_1(b_1e^{-c_1y_E}+b_3e^{-c_1y_E-c_2y_T})$。因为 $b_1>0$、$b_3>0$，括号为正，偏导为负。
- 对 $y_T$ 求偏导：$-c_2(b_2e^{-c_2y_T}+b_3e^{-c_1y_E-c_2y_T})$。因为 $b_2<0$ 且 $b_2<-b_3$（即 $b_3<|b_2|$），$b_2+b_3e^{-c_1y_E}<0$，偏导为正。

$b_3$ 是交互项：它让“疗效快”与“毒性晚”的联合效用不是简单相加，而是有一个随两个时间同时变化的修正。

**拟合结果**（原书非线性最小二乘）：
$$
(\hat c_1,\hat c_2,\hat b_1,\hat b_2,\hat b_3)
=(0.0631,\ 0.1088,\ 9.3557,\ -7.8677,\ 0.5301).
$$
代入后
$$
U_{\max}=U^o(0,12)=7.3671,\qquad
U_{\min}=U^o(12,0)=-3.2315,
$$
归一化分母 $10.5986$。R 脚本第 6 节复算了 Table 11.3 的 25 个拟合值，最大绝对差 0.046，基本可视为四舍五入一致。

<div class="table-wrap">
<table class="compact">
<caption>Table 11.3（原书）：MM auto-SCT 试验中，疗效时间与毒性时间子矩形的效用。每格两个数依次为提炼效用 $U^{(e)}$ 与模型拟合 $\hat U$</caption>
<thead>
<tr><th rowspan="2">毒性时间<br>（月）</th><th colspan="5">疗效时间（月）</th></tr>
<tr><th>[0,1)</th><th>[1,3)</th><th>[3,6)</th><th>[6,9)</th><th>[9,12)</th></tr>
</thead>
<tbody>
<tr><td>[9,12)</td><td>95, 93.9</td><td>88, 86.0</td><td>74, 74.5</td><td>64, 62.8</td><td>54, 53.1</td></tr>
<tr><td>[6,9)</td><td>85, 85.3</td><td>76, 77.4</td><td>63, 65.8</td><td>53, 54.0</td><td>43, 44.3</td></tr>
<tr><td>[3,6)</td><td>75, 73.5</td><td>64, 65.5</td><td>52, 53.8</td><td>42, 41.9</td><td>32, 32.1</td></tr>
<tr><td>[1,3)</td><td>62, 60.2</td><td>52, 52.1</td><td>41, 40.3</td><td>31, 28.3</td><td>21, 18.4</td></tr>
<tr><td>[0,1)</td><td>50, 50.3</td><td>40, 42.2</td><td>30, 30.2</td><td>20, 18.1</td><td>10, 8.1</td></tr>
</tbody>
</table>
</div>

**例**：疗效区间 $1<y_E<3$、毒性区间 $3<y_T<6$ 的子矩形中点是 $(2,4.5)$；提炼效用 $U^{(e)}=64$，拟合 $\hat U=65.5$。R 脚本复算 $U(2,4.5)=65.50$。

**怎么读这张表**：

- 左上角（疗效快、毒性晚）效用最高：95/93.9；
- 右下角（疗效慢、毒性早）效用最低：10/8.1；
- 同一行向下（毒性越来越早），效用下降；
- 同一列向右（疗效越来越慢），效用下降；
- 拟合值与提炼值大多相差 ≤2 分，个别（如 [9,12) 行 [9,12) 列 53.1 vs 54）差 1 分左右；这说明参数曲面抓住了主要形状，但不是逐格插值。

### 11.3.5 边际模型：参数化标准化剂量 (11.7)

在事件时间模型里，剂量对 $Y_k$ 的影响可能不是线性的；相邻剂量 $d_j\to d_{j+1}$ 的变化在中间剂量处可能产生不同量级的效用变化。原书借用第 8 章联合用药模型的做法，定义**结局特异性**的标准化剂量：
$$
d^\lambda_{k,j}
=\frac{d_1}{\bar d}
+\left(\frac{d_j-d_1}{d_J-d_1}\right)^{\lambda_k}
\left(\frac{d_J-d_1}{\bar d}\right),
\qquad
\bar d=\frac{d_1+\cdots+d_J}{J},
\tag{11.7}
$$
对 $k=E,T$、$j=1,\ldots,J$。

性质：

- $j=1$：第二项为 0，$d^\lambda_{k,1}=d_1/\bar d$；
- $j=J$：第二项为 $\frac{d_J-d_1}{\bar d}$，所以 $d^\lambda_{k,J}=d_J/\bar d$；
- 端点不依赖 $\lambda_k$；$\lambda_k$ 只改变中间剂量的位置。

本例 $d=(140,180,200)$、$\bar d=173.33$。R 脚本第 8 节给出：

| $\lambda$ | d1 | d2 | d3 |
|---:|---:|---:|---:|
| 0.5 | 0.8077 | 1.0903 | 1.1538 |
| 1.0 | 0.8077 | 1.0385 | 1.1538 |
| 2.0 | 0.8077 | 0.9615 | 1.1538 |

$\lambda=.5$ 把中间剂量往高处推，$\lambda=2$ 把中间剂量往低处推。这样可以用一个参数控制“中间剂量相对于两端的位置”，而不必假设线性间距。

### 11.3.6 广义 gamma 边际 (11.8)–(11.9)

对每个结局 $k=E,T$，边际密度为
$$
f_k(t\mid\rho,\theta_k)
=\frac{t^{\phi_{k,1}-1}e^{-t/\phi_{k,2}}}
{\Gamma(\phi_{k,1})\,\phi_{k,2}^{\phi_{k,1}}},
$$
其中 $\Gamma(\cdot)$ 是 gamma 函数。形状参数 $\phi_{k,1}$ 与尺度参数 $\phi_{k,2}$ 都随剂量与方案变化：
$$
\phi_{k,1}\{(j,m),\theta_k\}
=\beta_{k,1}\left(\gamma_{k,m}\,d^\lambda_{k,j}\right)^{-\alpha_{k,1}},
\tag{11.8}
$$
$$
\log\{\phi_{k,2}\{(j,m),\theta_k\}+1\}
=\beta_{k,2}\left(\gamma_{k,m}\,d^\lambda_{k,j}\right)^{-\alpha_{k,2}}.
\tag{11.9}
$$

参数含义：

- $\beta_{k,1}$ 可看作通常的 gamma 形状参数；$\beta_{k,2}$ 可看作通常的尺度参数；
- $\alpha_{k,1},\alpha_{k,2},\beta_{k,1},\beta_{k,2}>0$；
- $\gamma_{k,m}\in[0,2]$ 是方案 $m$ 对结局 $k$ 的乘性剂量系数；
- $\gamma_{k,m}<1$ 表示该方案在相同标准化剂量下“更弱”（事件更晚），$\gamma_{k,m}>1$ 表示“更强”（事件更早）。

为什么用广义 gamma 而不是 lognormal/Weibull？原书说，基于初步模拟，它在多种方案–结局情景和真实事件时间分布下更稳健；而且它允许**形状和尺度都随剂量/方案变化**，比传统只让尺度变化更灵活。形状参数控制分布形状（例如风险是升、降还是先升后降），尺度参数控制时间尺度；两者都随剂量变化，才能拟合“低剂量疗效慢、高剂量疗效快且毒性也快”的复杂模式。

**教学补充：$\log(\phi_2+1)$ 而不是 $\log\phi_2$。** 加 1 是为了让 $\phi_2>0$ 的约束在无约束优化中更稳定，并避免 $\phi_2$ 接近 0 时对数爆炸。这不是模型的结构性部分，而是数值参数化。

### 11.3.7 联合分布：FGM copula (11.11)

**编号顺序说明**：原书先写似然 (11.10)、再写 copula (11.11)。本教程为了先讲清“联合分布怎么来”，把 copula 放在似然之前，所以这里先出现 (11.11)。编号保持原书不变。

先定 $Y_E$ 与 $Y_T$ 的边际，再用 copula 生成联合。原书用 FGM copula：
$$
F_{E,T}(y_E,y_T\mid\zeta)
=F_E(y_E)F_T(y_T)\{1+\zeta\bar F_E(y_E)\bar F_T(y_T)\},
\tag{11.11}
$$
其中 $\zeta\in[-1,1]$ 是关联参数，$\bar F=1-F$。

对应地，联合生存函数为
$$
\bar F_{E,T}(y_E,y_T)
=F_{E,T}(y_E,y_T)+\bar F_E(y_E)+\bar F_T(y_T)-1.
$$
联合 pdf 为
$$
f_{E,T}(y_E,y_T\mid\zeta)
=f_E(y_E)f_T(y_T)\left[1+\zeta\{1-2F_E(y_E)\}\{1-2F_T(y_T)\}\right].
$$
条件积分（用于删失项）：
$$
\int_a^\infty f_{E,T}(y,y_T)\,dy
=\bar F_E(a)f_T(y_T)\left[1-\zeta F_E(a)\{1-2F_T(y_T)\}\right].
$$

R 脚本第 9 节用指数边际（$Y_E\sim\mathrm{Exp}(.10)$、$Y_T\sim\mathrm{Exp}(.20)$、$\zeta=.5$）做了数值积分校验：闭式与数值积分的差约 $3\times10^{-12}$。这说明 (11.11) 的删失项公式与 copula 定义一致。

**$\zeta$ 的先验**：原书取 $\zeta\sim\mathrm{Beta}(1.1,1.1)$ 并重新缩放到 $(-1,1)$。$\zeta=0$ 表示疗效与毒性时间独立；正 $\zeta$ 表示“疗效快”与“毒性晚”正相关（都对应较好的方向）；负 $\zeta$ 表示相反。注意这里的“相关”是时间顺序上的关联，不是临床上的因果。

### 11.3.8 似然 (11.10) 与区间删失

在时刻 $t^*$，患者 $i$ 的观测是 $(Y^o_{i,E,t^*},Y^o_{i,T,t^*},\delta_{i,E,t^*},\delta_{i,T,t^*})$。若两个事件都连续观察，似然 (11.10) 分四行：

$$
L_i=
\begin{cases}
f_{E,T}(Y^o_E,Y^o_T), & \delta_E=1,\delta_T=1,\\
\int_{v=Y^o_T}^{\infty}f_{E,T}(Y^o_E,v)\,dv, & \delta_E=1,\delta_T=0,\\
\int_{u=Y^o_E}^{\infty}f_{E,T}(u,Y^o_T)\,du, & \delta_E=0,\delta_T=1,\\
\bar F_{E,T}(Y^o_E,Y^o_T), & \delta_E=0,\delta_T=0.
\end{cases}
\tag{11.10}
$$

四行的含义：

1. 两个事件都观察到：联合 pdf；
2. 疗效观察到、毒性右删失：对毒性时间从 $Y^o_T$ 到 $\infty$ 积分；
3. 毒性观察到、疗效右删失：对疗效时间从 $Y^o_E$ 到 $\infty$ 积分；
4. 两个都删失：联合生存函数。

**区间删失的疗效**：在 MM 试验中，$Y_E$ 不是连续观察，而是在 $1,3,6,9,12$ 个月评估。设切点
$$
0=a_0<a_1<\cdots<a_{L-1}<a_L=\infty,\qquad
A_l=(a_{l-1},a_l].
$$
若疗效在 $a_{l-1}$ 前未出现、在 $a_l$ 前出现，则 $Y_E\in A_l$。把 $(Y^o_{i,E},\delta_{i,E})$ 替换为示性向量 $\delta_{i,E}=(\delta_{i,E,1},\ldots,\delta_{i,E,L})$，只有一个分量为 1。

- 若毒性已观察到（$\delta_{i,T}=1$），第 $i$ 例的似然贡献为
$$
\prod_{l=1}^L\left\{P^{(1)}_{E,T}(A_l,Y^o_{i,T})\right\}^{\delta_{i,E,l}},
$$
其中
$$
P^{(1)}_{E,T}(A_l,Y^o_T)
=f_T(Y^o_T)\{F_E(a_l)-F_E(a_{l-1})\}
\left[1+\zeta\{2F_T(Y^o_T)-1\}\{F_E(a_l)+F_E(a_{l-1})-1\}\right].
$$
- 若毒性尚未发生（$\delta_{i,T}=0$，在 $t^*$ 右删失），则
$$
P^{(2)}_{E,T}(A_l,Y^o_T)
=\bar F_T(Y^o_T)\{F_E(a_l)-F_E(a_{l-1})\}
\left[1+\zeta F_T(Y^o_T)\{F_E(a_l)+F_E(a_{l-1})-1\}\right].
$$
合并：
$$
L_i=\prod_{l=1}^L\left[
P^{(1)}_{E,T}(A_l,Y^o_{i,T})^{\delta_{i,T}}
P^{(2)}_{E,T}(A_l,Y^o_{i,T})^{1-\delta_{i,T}}
\right]^{\delta_{i,E,l}}.
$$

**教学补充：为什么不能直接把 $Y_E$ 当作已知时间？** 因为数据库只在评估点更新；若患者在 3 个月时才有疗效，真实疗效时间在 $(1,3]$ 内，具体哪一天未知。把它当作 3 个月会高估“疗效慢”的精度；区间似然把整个区间概率算进去，才是正确的不确定性。

### 11.3.9 可接受性与 $\mathcal A^*$

对每个结局 $k=E,T$，设参考时间 $t^{ref}_k$。医生给定毒性上限 $\bar\pi_T$ 与疗效下限 $\underline\pi_E$，以及概率截点 $p_T,p_E$。在时刻 $t^*$，方案 $\rho$ 不可接受，若

$$
\Pr\{F_T(t^{ref}_T\mid\rho,\theta)>\bar\pi_T\mid\mathcal D^*\}>p_T,
$$
或
$$
\Pr\{F_E(t^{ref}_E\mid\rho,\theta)<\underline\pi_E\mid\mathcal D^*\}>p_E.
$$

可接受集记为 $\mathcal A^*$。注意这里监控的是**到参考时间的累积事件概率**，不是瞬时风险；$\bar\pi_T$ 和 $\underline\pi_E$ 是概率界限，不是时间。

### 11.3.10 设计 1：两阶段、非嵌套方案

当方案之间不嵌套（不能按 $\gamma_{k,1}<\cdots<\gamma_{k,M}$ 排序）时，原书用设计 1。

**阶段 1**：让每个方案都获得最小样本量，同时在方案内优化剂量。

- 设 $N_1$ 是阶段 1 最大样本量；患者按规模 $c$ 的队列治疗；$N_1$ 应是 $Jc$ 的倍数，并接近 $N/2$。
- 原文例：$N=72$、$M=3$、$c=3$，则 $Mc=9$，$N_1=36$ 给出每个方案 $36/9=4$ 个队列。
- 记 $n(j,m)$ 为方案 $m$ 剂量 $j$ 的受治患者数。
- 阶段 1 开始时，把 $M$ 个规模 $c$ 的队列公平随机到各方案，约束每个方案恰好 $c$ 例（即每个方案一个队列）。
- 在方案 $m$ 内，从最低剂量开始、不跳级，下一例治于 $j^{opt}(m)$，除非
$$
n(j^{opt}(m),m)\ge \max_{j\ne j^{opt}(m),\,(j,m)\in\mathcal A^*}\{n(j,m)\}+\Delta_1c.
\tag{11.12}
$$
- 若 (11.12) 成立，则在方案 $m$ 内按与 $u((j,m),\mathcal D^*)$ 成比例的概率，在可接受剂量间做 AR；重复到 $N_1$ 例。

**直白读法**：阶段 1 是“方案内贪心”。先把最优剂量 $j^{opt}(m)$ 治够；当它在方案 $m$ 内的样本量比任何其他可接受剂量多出 $\Delta_1c$ 例时，才在该方案内开始 AR。$\Delta_1$ 取 1、2、3 这类小整数，控制样本量不平衡。

**阶段 2**：对其余 $N-N_1$ 例，在全部 $JM$ 个方案中选使 $u(j,m,\mathcal D^*)$ 最大的 $(j,m)$，除非
$$
n(j^{opt}(m^{opt}),m^{opt})
\ge \max_{m\ne m^{opt},\,(j^{opt}(m),m)\in\mathcal A^*}
\{n(j^{opt}(m),m)\}+\Delta_2c.
\tag{11.13}
$$
若 (11.13) 成立，则按与 $u((j^{opt}(m),m),\mathcal D^*)$ 成比例的概率，在方案间做 AR。

**阶段 1 的 AR 概率**：
$$
r_1(j,m)=\frac{u((j,m),\mathcal D^*)I\{(j,m)\in\mathcal A^*\}}
{\sum_{j'=1}^J u((j',m),\mathcal D^*)I\{(j',m)\in\mathcal A^*\}}.
$$
**阶段 2 的 AR 概率**：
$$
r_2(m)=\frac{u((j^{opt}(m),m),\mathcal D^*)I\{(j^{opt}(m),m)\in\mathcal A^*\}}
{\sum_{m'=1}^M u((j^{opt}(m'),m'),\mathcal D^*)I\{(j^{opt}(m'),m')\in\mathcal A^*\}}.
$$

**为什么分两阶段？** 如果直接全局贪心，早期某个方案可能因为偶然的低效用估计而永远得不到患者，它的真正最优剂量也永远无法被发现。阶段 1 强制每个方案至少有一个队列、并在方案内推进剂量；阶段 2 才允许全局比较。这是一个“先公平探索、后集中利用”的设计。

### 11.3.11 设计 2 与嵌套方案

**设计 2** 是贪心设计，比设计 1 简单得多：

- 在全部 $JM$ 个组合中，直接选 $\mathcal A^*$ 内使 $u(j,m,\mathcal D^*)$ 最大的 $\rho$；
- 约束：方案内剂量递增不跳级；
- 方案选择用不放回的公平随机化，贯穿整个试验；方案内选当前最优剂量 $j^{opt}(m)$。

设计 2 没有阶段 1 的“最低样本量”保护。它可能在早期被一个偶然高估的方案吸住，因而更容易卡在次优方案；这就是 Table 11.6 要比较的。

**嵌套方案**：若方案之间有
$$
\gamma_{k,1}<\gamma_{k,2}<\cdots<\gamma_{k,M},\qquad k=E,T,
$$
则 $Y_E$ 和 $Y_T$ 都随方案 $m$ 与剂量 $j$ 随机序递增。此时“递增”同时关乎 $j$ 与 $m$，可以在二维网格上做“不跳级”的递增：

- 从 $(j,m)$ 出发，只能考虑三个相邻的未试组合 $(j+1,m)$、$(j,m+1)$、$(j+1,m+1)$；
- 不能从 $(j,m)$ 跳到 $(j+2,m-1)$，如果 $(j+1,m-1)$ 还未试过；
- 可选地，在近优方案间加入基于 $u$ 的 AR。

这类似 Braun et al. (2007) 的二维不跳级规则。嵌套结构把“方案效应”变成“方案也是剂量强度的另一个轴”，因此可以用一个二维递增路径同时探索剂量与方案。

### 11.3.12 半竞争风险：死亡与非致死毒性

实际随访中，患者可能在出现疗效前死亡，或因毒性终止随访。原书用半竞争风险模型处理：

- $\delta_{TD}=1$：致死性毒性（死亡或终止随访），此时 $Y_T$ 删失 $Y_E$；
- $\delta_{TA}=1$：非致死性毒性，随访可继续，仍可能观察到 $Y_E$；
- $\delta_{TD}+\delta_{TA}=\delta_T$；当 $\delta_T=1$ 时，$(\delta_{TD},\delta_{TA})$ 取 $(1,0)$ 或 $(0,1)$；当 $\delta_T=0$ 时取 $(0,0)$。

若致死性毒性发生在疗效之前（$\delta_{TD}=1$ 且 $Y_T<Y_E$），则 $Y_E$ 无法观察。处理办法是定义
$$
Y_E=+\infty,\qquad \delta_E=1,
$$
并把 $(Y_E,Y_T)$ 的定义域从 $[0,\infty)^2$ 扩张为单点紧化
$$
\mathcal R_2^+=[0,\infty)^2\cup[\{+\infty\}\times[0,\infty)].
$$
这相当于把“死亡”编码为“疗效时间无穷大”，从而在似然里保留这条信息，而不是简单删失。

扩展分布 $f^+_{E,T,D}$ 用 $\pi_{TD}=\Pr(\delta_{TD}=1)$ 与条件概率定义：
$$
f^+_{E,T\mid D}(y_E,y_T\mid\delta_{TD}=0)=f_{E,T}(y_E,y_T),
$$
$$
f^+_{E,T\mid D}(y_E,y_T\mid\delta_{TD}=1)
=f_{E,T}(y_E,y_T)I(y_E<y_T)+f_T(y_T)\pi_{NE}I(y_E>y_T),
$$
其中 $\pi_{NE}=\Pr(Y_E>Y_T)$ 是在致死性毒性下“死亡先于疗效”的概率。

**效用修正**：把原效用 $U(y_E,y_T)/100$ 当作随访区间 $[0,\bar t_{T,\max}]$ 上的生存时间折减因子：
$$
U^+(y_E,y_T)=
\begin{cases}
\bar t_{T,\max}\,U(y_E,y_T)/100, & \delta_{TA}=1,\\
y_{TD}\,U(y_E,y_T)/100, & \delta_{TD}=1.
\end{cases}
$$
这保证：在同样的 $y_E,y_T$ 下，非致死毒性（$\delta_{TA}=1$）的效用高于死亡（$\delta_{TD}=1$）。也就是说，死亡不仅是一个“毒性事件”，还截断了后续生存时间，必须额外折减。

**似然修正**： (11.10) 的第 2、4 行不变（$Y_T$ 右删失）；第 1 行改为
$$
\{f_{E,T}(Y^o_E,Y^o_T)\}^{I(Y^o_E<+\infty)}
\{f_T(Y^o_T)\pi_{NE}\}^{I(Y^o_E=+\infty)}
\pi_{TD}^{\delta_{TD}}(1-\pi_{TD})^{\delta_{TA}}
$$
的 $\delta_E\delta_T$ 次幂；第 3 行把 $\delta_T$ 换成 $\delta_{TA}$。细节不必背，关键是把“死亡”与“非致死毒性”分开编码。

### 11.3.13 先验与模拟

**先验**：

- 正实值参数 $\alpha_{E,1},\alpha_{E,2},\beta_{E,1},\beta_{E,2},\lambda_E,\alpha_{T,1},\alpha_{T,2},\beta_{T,1},\beta_{T,2},\lambda_T$ 取对数正态先验；
- 均值由 Table 11.4 的专家取值，用基于伪样本的方法确定；方差通过模拟校准；
- $\zeta\sim\mathrm{Beta}(1.1,1.1)$，重新缩放到 $(-1,1)$；
- $\{\gamma_{E,m},\gamma_{T,m}\}$ 取定义域 $[0,2]$、参数 $(47.3,47.3)$ 的高度集中 Beta 先验，使
$$
\Pr(0.80<\gamma_{k,m}<1.20)=0.95.
$$
为什么要如此集中？因为 $\gamma_{k,m}$ 以乘性方式作用在 $d^\lambda_{k,j}$ 上；$\gamma=.80$ 或 $1.20$ 就可能让某些标准化剂量跨越一个以上剂量档。若先验太分散，模型可能把“剂量效应”误判为“方案效应”，尤其在中间剂量效用最高的情景。集中先验并不等于“不给数据机会”：在 $[.8,1.2]$ 内的小变化就足以改变后验平均效用，数据仍能更新它。

Table 11.4 的先验均值：

<div class="table-wrap">
<table class="compact">
<caption>Table 11.4（原书）：auto-SCT 试验中专家给定的 $F_E(t\mid\rho)$ 与 $F_T(t\mid\rho)$ 先验均值；每个总剂量下，1 天与 2 天方案的先验均值相同</caption>
<thead>
<tr><th rowspan="2">随访天数</th><th colspan="3">$F_E$ 先验均值（美法仑剂量）</th><th colspan="3">$F_T$ 先验均值（美法仑剂量）</th></tr>
<tr><th>140</th><th>180</th><th>200</th><th>140</th><th>180</th><th>200</th></tr>
</thead>
<tbody>
<tr><td>1</td><td>–</td><td>–</td><td>–</td><td>.01</td><td>.02</td><td>.03</td></tr>
<tr><td>3</td><td>–</td><td>–</td><td>–</td><td>.05</td><td>.07</td><td>.09</td></tr>
<tr><td>6</td><td>–</td><td>–</td><td>–</td><td>.15</td><td>.18</td><td>.20</td></tr>
<tr><td>10</td><td>–</td><td>–</td><td>–</td><td>.25</td><td>.30</td><td>.32</td></tr>
<tr><td>14</td><td>–</td><td>–</td><td>–</td><td>.30</td><td>.35</td><td>.40</td></tr>
<tr><td>28</td><td>–</td><td>–</td><td>–</td><td>.33</td><td>.38</td><td>.43</td></tr>
<tr><td>30</td><td>.05</td><td>.08</td><td>.10</td><td>–</td><td>–</td><td>–</td></tr>
<tr><td>90</td><td>.09</td><td>.11</td><td>.15</td><td>–</td><td>–</td><td>–</td></tr>
<tr><td>180</td><td>.13</td><td>.16</td><td>.19</td><td>.34</td><td>.39</td><td>.44</td></tr>
<tr><td>270</td><td>.16</td><td>.19</td><td>.24</td><td>–</td><td>–</td><td>–</td></tr>
<tr><td>360</td><td>.20</td><td>.25</td><td>.30</td><td>.35</td><td>.40</td><td>.45</td></tr>
</tbody>
</table>
</div>

**读表注意**：

- 疗效在 30、90、180、270、360 天评估；毒性在 1、3、6、10、14、28 天连续观察，另在 180、360 天也有评估。
- 同一行内，$F_E$ 与 $F_T$ 都随剂量增大而增大；同一列内，都随随访时间增大而增大。R 脚本第 7 节验证了这四个单调性。
- 1 天与 2 天方案的先验均值相同，是**先验假设**，不是数据结论。这个假设让先验不偏向任一方案；方案差异由数据和 $\gamma_{k,m}$ 的后验来发现。

**模拟设置**：$N_1=36$、$N=72$、$c=3$；$Y_T$ 连续监测，$Y_E$ 在 1、3、6、9、12 月区间删失；八个情景，每情景 3000 次；比较设计 1、贪心设计 2、完全平衡设计（六个 $\rho$ 各 12 例，试验结束选 $u(\rho,\text{data})$ 最大者，不做期中决策）。

情景 1–6 的结构：

1. 无方案效应，毒性可接受，疗效随剂量增加；
2. 无方案效应，但毒性高得多，最低剂量效用最高；
3. 2 天方案因疗效更高而更优；
4. 1 天方案更优；
5. 无方案效应，中间剂量最好；
6. 两种方案的效用都呈“V”形：中间剂量最低、最高剂量最优。

情景 7、8 是所有方案都毒性或疗效不可接受，原书没有列表；设计会以高概率提前停止、不选任何 $(j,m)$。

Table 11.5 是设计 1 的完整结果：

<div class="table-wrap">
<table class="compact">
<caption>Table 11.5（原书）：样本量 72、队列 3 的设计 1 模拟；真实事件时间服从对数正态。每情景三行依次为真实平均效用、选中比例（%）、平均受治患者数；$R_{select}$/$R_{treat}$ 列对应后两行</caption>
<thead>
<tr><th>情景</th><th>指标</th><th>1d1</th><th>1d2</th><th>1d3</th><th>2d1</th><th>2d2</th><th>2d3</th><th>$R_{select}$</th><th>$R_{treat}$</th></tr>
</thead>
<tbody>
<tr><td rowspan="3">S1</td><td>$\bar u^{true}$</td><td>52.2</td><td>57.5</td><td><strong>62.9</strong></td><td>52.2</td><td>57.5</td><td><strong>62.9</strong></td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>5</td><td>8</td><td>38</td><td>5</td><td>8</td><td>35</td><td>0.82</td><td>–</td></tr>
<tr><td># Pats</td><td>11.6</td><td>9.8</td><td>14.5</td><td>11.6</td><td>9.5</td><td>14.4</td><td>–</td><td>0.54</td></tr>
<tr><td rowspan="3">S2</td><td>$\bar u^{true}$</td><td><strong>59.0</strong></td><td>53.7</td><td>48.1</td><td><strong>59.0</strong></td><td>53.7</td><td>48.1</td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>39</td><td>7</td><td>4</td><td>39</td><td>6</td><td>5</td><td>0.85</td><td>–</td></tr>
<tr><td># Pats</td><td>22.6</td><td>8.2</td><td>5.0</td><td>22.7</td><td>8.2</td><td>4.9</td><td>–</td><td>0.75</td></tr>
<tr><td rowspan="3">S3</td><td>$\bar u^{true}$</td><td>53.1</td><td>58.4</td><td>63.8</td><td>56.8</td><td>62.1</td><td><strong>67.6</strong></td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>3</td><td>5</td><td>16</td><td>6</td><td>12</td><td>58</td><td>0.81</td><td>–</td></tr>
<tr><td># Pats</td><td>11.1</td><td>9.1</td><td>12.9</td><td>11.6</td><td>10.5</td><td>16.5</td><td>–</td><td>0.54</td></tr>
<tr><td rowspan="3">S4</td><td>$\bar u^{true}$</td><td><strong>58.6</strong></td><td>54.6</td><td>49.7</td><td>55.4</td><td>51.4</td><td>46.5</td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>54</td><td>12</td><td>5</td><td>18</td><td>5</td><td>5</td><td>0.80</td><td>–</td></tr>
<tr><td># Pats</td><td>23.1</td><td>9.0</td><td>5.1</td><td>21.0</td><td>8.3</td><td>5.1</td><td>–</td><td>0.69</td></tr>
<tr><td rowspan="3">S5</td><td>$\bar u^{true}$</td><td>52.9</td><td><strong>63.6</strong></td><td>50.2</td><td>52.9</td><td><strong>63.6</strong></td><td>50.2</td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>8</td><td>34</td><td>6</td><td>9</td><td>36</td><td>6</td><td>0.74</td><td>–</td></tr>
<tr><td># Pats</td><td>13.0</td><td>16.7</td><td>6.2</td><td>12.8</td><td>16.7</td><td>6.2</td><td>–</td><td>0.54</td></tr>
<tr><td rowspan="3">S6</td><td>$\bar u^{true}$</td><td>53.5</td><td>48.1</td><td><strong>56.5</strong></td><td>53.5</td><td>48.1</td><td><strong>56.5</strong></td><td>–</td><td>–</td></tr>
<tr><td>% Sel</td><td>21</td><td>4</td><td>23</td><td>21</td><td>4</td><td>25</td><td>0.76</td><td>–</td></tr>
<tr><td># Pats</td><td>17.2</td><td>7.3</td><td>11.0</td><td>17.2</td><td>7.2</td><td>11.2</td><td>–</td><td>0.62</td></tr>
</tbody>
</table>
</div>

**读 Table 11.5 的三个层次**：

1. **真实效用**：S1 的高剂量两端都 62.9；S2 最低剂量 59.0；S3 2 天高剂量 67.6；S4 1 天最低剂量 58.6；S5 中间剂量 63.6；S6 高剂量两端 56.5。S1/S5/S6 的两个方案真值相同（无方案效应）。
2. **选中比例**：多数质量落在真实高效用附近。S3 的 2 天高剂量选中 58%；S4 的 1 天最低剂量选中 54%；S1 两个高剂量合计 73%；S2 两个最低剂量合计 78%。
3. **受治患者数**：与选中比例同向。S1 高剂量共 28.9 例（1 天 14.5、2 天 14.4）；S2 最低剂量共 45.3 例；S3 2 天高剂量 16.5 例；S4 1 天最低 23.1 例；S5 中间剂量共 33.4 例；S6 高剂量共 22.2 例。

$\bar u^{true}$ 是“真实平均效用”，是设计要最大化的目标；`% Sel` 是 3000 次模拟中最终选中该方案的比例；`# Pats` 是平均分配到该方案的患者数。三行不能互相替代。

**注意 $R_{select}$ 与 `% Sel` 不相等**：S1 两个最优方案选中 38+35=73%，但 $R_{select}=.82$。这说明 $R_{select}$ 不是“选中某一个指定最优方案”的比例，而是某种“选中真实效用足够接近最优的方案”的汇总指标。原书没有在本章给出 $R_{select}/R_{treat}$ 的正式定义，Table 11.6 的括号 $(1),(2),(3),(0)$ 也没有解释（问题 117）。所以不能把 .82 当作 73% 的另一种写法。

Table 11.6 比较三个设计：

<div class="table-wrap">
<table class="compact">
<caption>Table 11.6（原书）：设计 1、贪心设计 2、非自适应平衡设计的 $R_{select}$ 与 $R_{treat}$；括号内数字原书未解释</caption>
<thead>
<tr><th rowspan="2">情景</th><th colspan="2">设计 1</th><th colspan="2">设计 2（贪心）</th><th colspan="2">平衡设计</th></tr>
<tr><th>$R_{select}$</th><th>$R_{treat}$</th><th>$R_{select}$</th><th>$R_{treat}$</th><th>$R_{select}$</th><th>$R_{treat}$</th></tr>
</thead>
<tbody>
<tr><td>1</td><td>0.82 (1)</td><td>0.54</td><td>0.78 (1)</td><td>0.45</td><td>0.85 (0)</td><td>0.50</td></tr>
<tr><td>2</td><td>0.85 (1)</td><td>0.75</td><td>0.85 (1)</td><td>0.84</td><td>0.85 (0)</td><td>0.51</td></tr>
<tr><td>3</td><td>0.81 (1)</td><td>0.54</td><td>0.78 (1)</td><td>0.48</td><td>0.83 (0)</td><td>0.50</td></tr>
<tr><td>4</td><td>0.80 (1)</td><td>0.69</td><td>0.80 (0)</td><td>0.77</td><td>0.80 (0)</td><td>0.51</td></tr>
<tr><td>5</td><td>0.74 (1)</td><td>0.54</td><td>0.65 (1)</td><td>0.48</td><td>0.77 (0)</td><td>0.40</td></tr>
<tr><td>6</td><td>0.76 (2)</td><td>0.62</td><td>0.75 (3)</td><td>0.62</td><td>0.77 (0)</td><td>0.55</td></tr>
</tbody>
</table>
</div>

**三条结论**：

1. **设计 1 对设计 2**：$R_{select}$ 在六个情景中全部 ≥ 设计 2（差值 +0.04、0、+0.03、0、+0.09、+0.01）；但 $R_{treat}$ 不是一致更好（S2、S4 设计 2 更高，S6 相同）。所以设计 1 的优势主要在“最终选对”，不在“试验中让患者受益”这一项上全面胜出。
2. **设计 1 对平衡设计**：$R_{select}$ 几乎相同（−0.03、0、−0.02、0、−0.03、−0.01），但 $R_{treat}$ 全部更高（+.04、+.24、+.04、+.18、+.14、+.07）。平衡设计把 12 例固定到每个方案，虽然最终选对率不差，但患者在试验中大量被分配到低效用方案，伦理上不可接受。
3. **设计 2 的失败模式**：它在 S5（中间剂量最优）的 $R_{select}$ 只有 .65，显著低于设计 1 的 .74；这是因为贪心早期可能被端点剂量的偶然高估计吸住，无法回到中间剂量。设计 1 的阶段 1 强制各方案内推进剂量，缓解了这个问题。

### 交互演示：教程图 11-D　拟合效用曲面与 Table 11.3 网格

```html
<div class="viz" data-viz id="viz-11-utility">
  <div class="viz-head">
    <p class="viz-title">教程图 11-D（重画 Figure 11.1）　拟合效用曲面</p>
    <p class="viz-sub">用原书拟合系数 $(c_1,c_2,b_1,b_2,b_3)=(.0631,.1088,9.3557,-7.8677,.5301)$ 画出 $U(y_E,y_T)$ 的 24×24 网格。拖动两个滑块选一个 $(y_E,y_T)$，读数会给出拟合效用与最近的 Table 11.3 子矩形（提炼值、拟合值）。曲面按模型计算，不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ye-11">疗效时间 $y_E$（月）<output id="ye-11-out">2.0</output></label>
        <input type="range" id="ye-11" min="0" max="12" step="0.5" value="2">
      </div>
      <div class="ctl">
        <label for="yt-11">毒性时间 $y_T$（月）<output id="yt-11-out">4.5</output></label>
        <input type="range" id="yt-11" min="0" max="12" step="0.5" value="4.5">
      </div>
    </div>
    <div id="fig-11-utility" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-utility"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>高效用</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.18"></span>低效用</span>
      <span class="item"><span class="swatch" style="border-top:1px dashed var(--ink);background:transparent"></span>等值线 25/50/75</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>当前 $(y_E,y_T)$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-utility");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-utility");
    var yeIn = document.getElementById("ye-11"), yeOut = document.getElementById("ye-11-out");
    var ytIn = document.getElementById("yt-11"), ytOut = document.getElementById("yt-11-out");
    var c1 = .0631, c2 = .1088, b1 = 9.3557, b2 = -7.8677, b3 = .5301;
    function Uo(ye, yt) { return b1*Math.exp(-c1*ye) + b2*Math.exp(-c2*yt) + b3*Math.exp(-c1*ye-c2*yt); }
    var Umax = Uo(0,12), Umin = Uo(12,0);
    function U(ye, yt) { return 100*(Uo(ye,yt)-Umin)/(Umax-Umin); }
    var Eint = [0,1,3,6,9,12], Tint = [0,1,3,6,9,12];
    var UE = [
      [95,88,74,64,54],
      [85,76,63,53,43],
      [75,64,52,42,32],
      [62,52,41,31,21],
      [50,40,30,20,10]
    ];
    var UF = [
      [93.9,86.0,74.5,62.8,53.1],
      [85.3,77.4,65.8,54.0,44.3],
      [73.5,65.5,53.8,41.9,32.1],
      [60.2,52.1,40.3,28.3,18.4],
      [50.3,42.2,30.2,18.1,8.1]
    ];
    function bucket(v, arr) {
      if (v >= arr[arr.length-1]) return arr.length-2;
      for (var i = 0; i < arr.length-1; i++) if (v >= arr[i] && v < arr[i+1]) return i;
      return 0;
    }
    function draw() {
      var ye = +yeIn.value, yt = +ytIn.value;
      yeOut.value = ye.toFixed(1); ytOut.value = yt.toFixed(1);
      var chart = new Chart(host, {
        height: 360, xDomain: [0,12], yDomain: [0,12],
        xTicks: 5, yTicks: 5, xLabel: "疗效时间 y_E（月）", yLabel: "毒性时间 y_T（月）",
        xFormat: function (v) { return String(v); }, yFormat: function (v) { return String(v); },
        margin: { top: 18, right: 24, bottom: 48, left: 64 }
      }).setScales([0,12],[0,12]).axes();
      var n = 24, w = 12/n;
      for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) {
        var yy = i*w + w/2, xx = j*w + w/2;
        var u = U(xx, yy);
        chart.rect(j*w, i*w, w + .03, w + .03, { color: "color-mix(in srgb, var(--series-1) " + Math.round(8 + 88*Math.max(0, Math.min(1, u/100))) + "%, var(--surface-1))", opacity: 1, stroke: "none" });
      }
      function contour(level) {
        var pts = [];
        for (var k = 0; k <= 48; k++) {
          var xe = 12*k/48, ee = Math.exp(-c1*xe), den = b2 + b3*ee;
          var target = Umin + (Umax-Umin)*level/100;
          var r = (target - b1*ee)/den;
          if (den !== 0 && r > 0 && r <= 1) {
            var yt2 = -Math.log(r)/c2;
            if (yt2 >= 0 && yt2 <= 12) pts.push([xe, yt2]);
          }
        }
        if (pts.length > 1) chart.line(pts, { color: "var(--ink)", width: 1, dash: "3 3", opacity: .38 });
      }
      contour(25); contour(50); contour(75);
      chart.rect(0, 0, 12, 12, { color: "transparent", opacity: 1, stroke: "var(--line)", strokeWidth: 1 });
      chart.vline(ye, { color: "var(--series-5)", width: 1.5, dash: "4 3" });
      chart.hline(yt, { color: "var(--series-5)", width: 1.5, dash: "4 3" });
      chart.dots([[ye, yt]], { color: "var(--series-5)", r: 4 });
      var ei = bucket(ye, Eint), ti = bucket(yt, Tint);
      var ue = UE[4-ti][ei], uf = UF[4-ti][ei];
      out.innerHTML = "<strong>$y_E=" + ye.toFixed(1) + "$，$y_T=" + yt.toFixed(1) + "$：拟合 $\\hat U=" + U(ye,yt).toFixed(1) +
        "$（0–100 尺度）。</strong><br>最近的 Table 11.3 子矩形：疗效 $[" + Eint[ei] + "," + Eint[ei+1] +
        ")$、毒性 $[" + Tint[ti] + "," + Tint[ti+1] + ")$；提炼 $U^{(e)}=" + ue + "$，拟合 $\\hat U=" + uf.toFixed(1) +
        "$。<br><span class='muted'>曲面由 (11.6) 与拟合系数计算；不是原书图片。效用随 $y_E$ 增大而下降、随 $y_T$ 增大而上升。</span>";
    }
    yeIn.addEventListener("input", draw); ytIn.addEventListener("input", draw); draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 交互演示：教程图 11-E　Table 11.5 的真实效用、选中比例与受治患者数

```html
<div class="viz" data-viz id="viz-11-alloc">
  <div class="viz-head">
    <p class="viz-title">教程图 11-E（重画 Table 11.5）　六个方案的真实效用与分配</p>
    <p class="viz-sub">选择情景与指标，比较六个方案（1d1–2d3）。真实效用、选中比例、平均受治患者数全部转录自原书 Table 11.5；本教程未重跑模拟。S1/S5/S6 的两个方案真值相同，是“无方案效应”的情景。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:250px">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-scen="0">1</button>
          <button class="btn" data-scen="1">2</button>
          <button class="btn" data-scen="2">3</button>
          <button class="btn" data-scen="3">4</button>
          <button class="btn" data-scen="4">5</button>
          <button class="btn" data-scen="5">6</button>
        </div>
      </div>
      <div class="ctl" style="min-width:270px">
        <label>指标</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-metric="u">真实效用</button>
          <button class="btn" data-metric="s">选中 %</button>
          <button class="btn" data-metric="p">患者数</button>
        </div>
      </div>
    </div>
    <div id="fig-11-alloc" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-alloc"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>1 天方案</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>2 天方案</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-alloc");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-alloc");
    var names = ["1d1","1d2","1d3","2d1","2d2","2d3"];
    var U = [
      [52.2,57.5,62.9,52.2,57.5,62.9],
      [59.0,53.7,48.1,59.0,53.7,48.1],
      [53.1,58.4,63.8,56.8,62.1,67.6],
      [58.6,54.6,49.7,55.4,51.4,46.5],
      [52.9,63.6,50.2,52.9,63.6,50.2],
      [53.5,48.1,56.5,53.5,48.1,56.5]
    ];
    var S = [
      [5,8,38,5,8,35],[39,7,4,39,6,5],[3,5,16,6,12,58],
      [54,12,5,18,5,5],[8,34,6,9,36,6],[21,4,23,21,4,25]
    ];
    var P = [
      [11.6,9.8,14.5,11.6,9.5,14.4],[22.6,8.2,5.0,22.7,8.2,4.9],
      [11.1,9.1,12.9,11.6,10.5,16.5],[23.1,9.0,5.1,21.0,8.3,5.1],
      [13.0,16.7,6.2,12.8,16.7,6.2],[17.2,7.3,11.0,17.2,7.2,11.2]
    ];
    var scen = 0, metric = "u";
    function draw() {
      var vals = metric === "u" ? U[scen] : metric === "s" ? S[scen] : P[scen];
      var maxv = Math.max.apply(null, vals);
      var yMax = metric === "u" ? 75 : metric === "s" ? 70 : 25;
      var chart = new Chart(host, {
        height: 330, xDomain: [0.4, 6.6], yDomain: [0, yMax],
        xTickValues: [1,2,3,4,5,6], yTicks: 5,
        xLabel: "方案（1 天：1–3；2 天：4–6）", yLabel: metric === "u" ? "真实平均效用" : metric === "s" ? "选中 %" : "平均患者数",
        xFormat: function (v) { return names[v-1]; },
        yFormat: function (v) { return metric === "s" || metric === "p" ? v.toFixed(0) : v.toFixed(1); },
        margin: { top: 20, right: 20, bottom: 48, left: 74 }
      }).setScales([0.4,6.6],[0,yMax]).axes();
      for (var i = 0; i < 6; i++) {
        chart.rect(i + 1 - .32, 0, .64, vals[i], { color: i < 3 ? "var(--series-1)" : "var(--series-2)", opacity: vals[i] === maxv ? .85 : .48 });
        if (vals[i] === maxv) chart.rect(i + 1 - .36, 0, .72, vals[i], { color: "transparent", opacity: 1, stroke: "var(--ink)", strokeWidth: 2, radius: 2 });
        chart.text(chart.x(i+1), chart.y(vals[i] + yMax*.035), metric === "u" ? vals[i].toFixed(1) : vals[i].toFixed(0), { anchor: "middle", size: 9 });
      }
      out.innerHTML = "<strong>情景 " + (scen+1) + "，指标 " + (metric === "u" ? "真实平均效用" : metric === "s" ? "选中比例" : "平均受治患者数") +
        "：</strong>六个方案为 " + vals.map(function (v, i) { return names[i] + "=" + (metric === "u" ? v.toFixed(1) : v.toFixed(0)); }).join(", ") +
        "。最大值 " + (metric === "u" ? maxv.toFixed(1) : maxv.toFixed(0)) + "。<br><span class='muted'>S1/S5/S6 两个方案真值相同；粗框标出当前指标最大值（并列时都框出）。数据转录自原书 Table 11.5，非本教程模拟。</span>";
    }
    var sb = document.querySelectorAll("#viz-11-alloc [data-scen]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var mb = document.querySelectorAll("#viz-11-alloc [data-metric]");
    Array.prototype.forEach.call(mb, function (b) {
      b.addEventListener("click", function () {
        metric = b.getAttribute("data-metric");
        Array.prototype.forEach.call(mb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 交互演示：教程图 11-F　Table 11.6 的三设计比较

```html
<div class="viz" data-viz id="viz-11-designs">
  <div class="viz-head">
    <p class="viz-title">教程图 11-F（重画 Table 11.6）　设计 1 vs 贪心设计 2 vs 平衡设计</p>
    <p class="viz-sub">选择情景与指标，比较三个设计的 $R_{select}$ 与 $R_{treat}$。数值全部转录自原书 Table 11.6；括号内的 $(1),(2),(3),(0)$ 原书未解释，本图不画括号。可观察：设计 1 的 $R_{select}$ 不低于设计 2，$R_{treat}$ 不低于平衡设计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-scen="0">1</button>
          <button class="btn" data-scen="1">2</button>
          <button class="btn" data-scen="2">3</button>
          <button class="btn" data-scen="3">4</button>
          <button class="btn" data-scen="4">5</button>
          <button class="btn" data-scen="5">6</button>
        </div>
      </div>
      <div class="ctl" style="min-width:230px">
        <label>指标</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-metric="sel">$R_{select}$</button>
          <button class="btn" data-metric="treat">$R_{treat}$</button>
        </div>
      </div>
    </div>
    <div id="fig-11-designs" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-11-designs"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>设计 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>设计 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>平衡设计</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-11-designs");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-11-designs");
    var names = ["设计 1","设计 2","平衡设计"];
    var SEL = [[.82,.78,.85],[.85,.85,.85],[.81,.78,.83],[.80,.80,.80],[.74,.65,.77],[.76,.75,.77]];
    var TRT = [[.54,.45,.50],[.75,.84,.51],[.54,.48,.50],[.69,.77,.51],[.54,.48,.40],[.62,.62,.55]];
    var scen = 0, metric = "sel";
    function draw() {
      var vals = metric === "sel" ? SEL[scen] : TRT[scen];
      var chart = new Chart(host, {
        height: 320, xDomain: [0.4, 3.6], yDomain: [0, 1],
        xTickValues: [1,2,3], yTicks: 5,
        yLabel: metric === "sel" ? "R_select" : "R_treat",
        xFormat: function (v) { return names[v-1]; },
        yFormat: function (v) { return v.toFixed(2); },
        margin: { top: 22, right: 20, bottom: 36, left: 68 }
      }).setScales([0.4,3.6],[0,1]).axes();
      for (var i = 0; i < 3; i++) {
        chart.rect(i + 1 - .28, 0, .56, vals[i], { color: "var(--series-" + (i+1) + ")", opacity: i === 0 ? .82 : .55 });
        chart.text(chart.x(i+1), chart.y(vals[i] + .035), vals[i].toFixed(2), { anchor: "middle", size: 11 });
      }
      var d12 = vals[0] - vals[1], d1b = vals[0] - vals[2];
      out.innerHTML = "<strong>情景 " + (scen+1) + "，指标 " + (metric === "sel" ? "$R_{select}$" : "$R_{treat}$") +
        "：</strong>设计 1 = " + vals[0].toFixed(2) + "，设计 2 = " + vals[1].toFixed(2) +
        "，平衡 = " + vals[2].toFixed(2) + "。设计 1 − 设计 2 = " +
        (d12 >= 0 ? "+" : "") + d12.toFixed(2) + "；设计 1 − 平衡 = " +
        (d1b >= 0 ? "+" : "") + d1b.toFixed(2) + "。<br><span class='muted'>S1–S6 的完整数值见 Table 11.6；$R_{select}$ 与 $R_{treat}$ 的定义原书未在本章给出。</span>";
    }
    var sb = document.querySelectorAll("#viz-11-designs [data-scen]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var mb = document.querySelectorAll("#viz-11-designs [data-metric]");
    Array.prototype.forEach.call(mb, function (b) {
      b.addEventListener("click", function () {
        metric = b.getAttribute("data-metric");
        Array.prototype.forEach.call(mb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---


## 11.4 案例：两项试验如何走完决策链

### 11.4.1 γ-分泌酶抑制剂：三分结局的决策链

这项试验的决策链可以拆成五步：

1. **定义结局**：每位患者只观测一个三分结局 $Y\in\{N,E,T\}$，其中 $E$ 是“有效且无毒”，$T$ 是“有毒且无有效”，$N$ 是“既无疗效也无毒性”。三格互斥，和为 1。
2. **设门控**：$\underline\pi_E=.30$、$\bar\pi_T=.20$。一个组合要可接受，必须同时满足“疗效概率不低于 .30”与“毒性概率不高于 .20”，而且要有足够后验证据（$\psi_E>p_E(n)$、$\psi_T>p_T(n)$）。
3. **建模型**：probit 链接下用 $\alpha_{j,m}$ 与 $\beta_{j,m}=\delta+\alpha_{j,m}$；$\alpha$ 链按 (11.1)–(11.2) 动态借用，$\delta$ 控制疗效优势。
4. **探索**：每个方案从最低剂量开始；方案内不跳级；只要还有方案未到最高剂量且其最高已试剂量安全，就按 $\psi_E$ 的比例把下一队列分到“下一档剂量”。
5. **收尾**：所有方案到顶或到毒后，在可接受集 $\mathcal A_n$ 中选 $\psi_E$ 最大者；若 $\mathcal A_n$ 为空，停止且不选。

Table 11.1/11.2 是这一决策链在四个**假设真值情景**下的模拟评估，不是该试验的实际观测结果。四个情景覆盖了：

- S1：方案 1 的中间剂量最优；
- S2：方案 3 的高剂量最优；
- S3：两个方案各有一个最优（方案 1 高剂量、方案 3 中间剂量）；
- S4：两个方案各有一个最优（方案 1 中间剂量、方案 2 中间剂量）。

每个情景的目标都由“疗效 ≥.30 且毒性 ≤.20”筛出，再取疗效最高者。R 脚本第 2 节自动复现了这张筛选表。

### 11.4.2 auto-SCT：事件时间结局的决策链

这项试验的决策链更长：

1. **提炼效用**：请医生把 12 个月的疗效与毒性时间各切成 5 段，填 25 个 $U^{(e)}$；再用 (11.6) 拟合曲面 $\hat U(y)$。
2. **建边际**：对每个方案 $(j,m)$，用广义 gamma 回归 (11.8)–(11.9) 描述 $Y_E$ 与 $Y_T$；$\gamma_{k,m}$ 允许方案效应非单调。
3. **建联合**：用 FGM copula (11.11) 把两个边际合起来，$\zeta$ 控制疗效–毒性时间关联。
4. **算后验**：由区间删失似然与先验得到 $u((j,m),\mathcal D^*)$。
5. **做门控**：在参考时间 $t^{ref}_E,t^{ref}_T$ 上检查 $F_E$ 与 $F_T$ 是否越过 $\underline\pi_E,\bar\pi_T$，得到 $\mathcal A^*$。
6. **分配**：非嵌套方案用设计 1（阶段 1 方案内探索、阶段 2 全局优化）或设计 2（全局贪心）。
7. **收尾**：达到 $N$ 或 $\mathcal A^*$ 为空时停止；否则选 $u$ 最大的可接受方案。

Table 11.5/11.6 是这一决策链在六个假设情景下的模拟评估，也不是实际试验结果。最重要的三条读数是：

- 设计 1 的目标选中比例随真实效用形状变化，但总体能把患者集中到高效用方案；
- 设计 1 的 $R_{select}$ 不低于设计 2，但 $R_{treat}$ 并非全面更高；
- 平衡设计的 $R_{select}$ 与设计 1 接近，但 $R_{treat}$ 明显更低，因此伦理上不可取。

### 11.4.3 两个案例的对照

| 维度 | γ-分泌酶抑制剂 | auto-SCT 美法仑 |
|---|---|---|
| 结局 | 三分结局 $N/E/T$ | 二维事件时间 $(Y_E,Y_T)$ |
| 优化目标 | 疗效概率最高且毒性可接受 | 后验平均效用最高且两条门控通过 |
| 方案结构 | 3 个方案，方案间不假设排序 | 2 个方案（1 天/2 天），方案内剂量有序，方案间不排序 |
| 模型 | probit + 动态借用 $\alpha$ 链 | 广义 gamma 边际 + FGM copula |
| 分配 | 方案内递增 + $\psi_E$ 比例 AR | 设计 1 两阶段 / 设计 2 贪心 |
| 主要风险 | 方案被早期随机波动冷落 | 中间剂量分不清、方案效应被误判为剂量效应 |
| 本讲复算 | R 脚本第 2–5 节 | R 脚本第 6–10 节 |

**教学补充：为什么 11.2 不需要效用，而 11.3 需要？** 因为 11.2 的结局是三格互斥的离散变量，医生可以直接用“疗效概率”和“毒性概率”做门控；11.3 的结局是二维连续时间，没有单一的“疗效概率”可最大化，必须把“疗效多快、毒性多晚”合成为一个标量效用。效用不是装饰，而是把二维目标压成一维决策目标的唯一方式。

---

## 11.5 用 R 复算本章数值

### 11.5.1 运行环境与命令

本机 R 4.6.0（2026-04-24），只用 base R，不依赖 `dfcrm`、`BOIN`、`bcrm`、`crmPack`、`rstan` 或 `rjags`。脚本路径为 `code/chapter-11.R`。

```bash
cd '/Users/lerist/work/翻译/claude tutorial/bayesian-phase-i-ii-designs'
Rscript code/chapter-11.R
```

脚本只做算术、表格转录与公式核对；它**没有**拟合三分结局模型，**没有**运行 MCMC/Gibbs，**没有**拟合广义 gamma–copula 模型，**没有**模拟任何试验。下面粘贴的是本次运行的原样输出（exit 0，125 行、6,144 字符）：

```text
R version: R version 4.6.0 (2026-04-24) 

== 1. Schedule-dependent MTDs ==
              schedule  mtd total days  intensity
1  single 30-min bolus 2100  2100    1 2100.00000
2     weekly x 3 weeks 1000  3000   21  142.85714
3 twice in weeks 1,3,5  300  1800   35   51.42857
MTD range: 300 to 2100 mg/m2; ratio = 7 
The same drug has three different MTDs; total dose alone does not identify the MTD.

== 2. Table 11.1: acceptable combinations and targets ==
Scenario  acceptable (dose,schedule)          target(s)            printed %Sel
S1        (1,1), (2,1), (2,2), (2,3), (3,1), (3,2), (4,2) (3,1)                0.3,4.6,1.5,19.2,48.3,4.3,8.7
S2        (1,3), (2,3), (3,2), (3,3), (4,2), (4,3) (4,3)                2.9,5.1,1.2,11.8,10.7,63.6
S3        (1,3), (2,1), (2,2), (2,3), (3,1), (3,2), (3,3), (4,1) (3,3), (4,1)         0.1,0.3,1.1,1.9,3.0,16.6,44.1,17.1
S4        (1,1), (1,2), (2,1), (2,2), (3,1)      (2,2), (3,1)         0.0,0.4,1.4,45.0,39.1
Acceptability uses pi_E >= .30 and pi_T <= .20 (the printed pi-bar_E is a symbol typo).
S1 : toxicity nondecreasing within schedule = TRUE ; efficacy nondecreasing = FALSE 
S2 : toxicity nondecreasing within schedule = TRUE ; efficacy nondecreasing = TRUE 
S3 : toxicity nondecreasing within schedule = TRUE ; efficacy nondecreasing = FALSE 
S4 : toxicity nondecreasing within schedule = TRUE ; efficacy nondecreasing = FALSE 
Efficacy in Scenarios 1/3/4 is not monotone at every step; the text allows it to rise then fall.

== 3. Table 11.2 totals ==
Scenario  sum %Sel  missing  sum #Pats  target %Sel  target #Pats
S1        96.8     3.2      38.7      (3,1)       
S2        99.2     0.8      40.0      (4,3)       
S3        99.1     0.9      39.7      (4,1)/(3,3) 
S4        99.8     0.2      40.1      (3,1)/(2,2) 
S1 target (3,1): %Sel = 48.3 ; #Pats = 8.2 
S2 target (4,3): %Sel = 63.6 ; #Pats = 10.8 
S3 targets (4,1) and (3,3): %Sel = 17.1 and 44.1 
S4 targets (3,1) and (2,2): %Sel = 39.1 and 45 ; sum = 84.1 
The missing % is not all 'inconclusive': it also contains non-target selections.
Table 11.5/11.6 patient totals are about 71.1-71.7, not 72, consistent with early stopping.

== 4. Adaptive cut-off illustration (N0 = 10 is a teaching assumption) ==
n=10: p_E(n)=p_T(n)=0.0500
n=20: p_E(n)=p_T(n)=0.0933
n=30: p_E(n)=p_T(n)=0.1367
n=40: p_E(n)=p_T(n)=0.1800
The cut-off rises from .05 to .18; a higher cut-off is more stringent for both gates.

== 5. Trinary model illustration ==
alpha_0=-1 under probit gives Phi(-1) = 0.1587 ; under logit it gives 0.2689 
The book's 'about 0.15' therefore implies the probit link in the simulation.
  dose      x   alpha   beta    pi0    pi1    pi2 sum
1  210 0.5316 -1.0000 0.5000 0.3085 0.5328 0.1587   1
2  273 0.6911  0.2759 1.7759 0.0379 0.3534 0.6087   1
3  336 0.8506  1.5519 3.0519 0.0011 0.0592 0.9397   1
4  395 1.0000  2.7468 4.2468 0.0000 0.0030 0.9970   1
The alpha_j chain is alpha_j = alpha_{j-1} + gamma(x_j-x_{j-1}) in this deterministic illustration.
beta_j = delta + alpha_j; pi1 = Phi(beta)-Phi(alpha), pi2 = Phi(alpha), pi0 = 1-Phi(beta).
Likelihood terms at dose 3: y=0 0.0011 ; y=1 0.0592 ; y=2 0.9397 

== 6. Table 11.3: fitted utility from (11.6) ==
Umax = 7.3671 ; Umin = -3.2315 ; denominator = 10.5986
Row = months to toxicity [9,12) ... [0,1); column = months to response [0,1) ... [9,12).
     [,1] [,2] [,3] [,4] [,5]
[1,] 93.9 86.0 74.5 62.8 53.1
[2,] 85.3 77.4 65.8 54.0 44.3
[3,] 73.5 65.5 53.8 41.9 32.1
[4,] 60.2 52.1 40.3 28.3 18.4
[5,] 50.3 42.2 30.2 18.1  8.1
Maximum absolute difference from Table 11.3: 0.046 
Example: y_E=2, y_T=4.5 gives U = 65.50 (book: 65.5).
Monotone in y_E (nonincreasing along increasing y_E): TRUE ; monotone in y_T (nondecreasing along increasing y_T): TRUE 

== 7. Table 11.4: elicited prior means ==
Prior mean F_E(t|rho): rows = days, columns = dose 140/180/200
    [,1] [,2] [,3]
30  0.05 0.08 0.10
90  0.09 0.11 0.15
180 0.13 0.16 0.19
270 0.16 0.19 0.24
360 0.20 0.25 0.30
Prior mean F_T(t|rho):
    [,1] [,2] [,3]
1   0.01 0.02 0.03
3   0.05 0.07 0.09
6   0.15 0.18 0.20
10  0.25 0.30 0.32
14  0.30 0.35 0.40
28  0.33 0.38 0.43
180 0.34 0.39 0.44
360 0.35 0.40 0.45
F_E increases with dose within each day: TRUE 
F_E increases with follow-up within each dose: TRUE 
F_T increases with dose within each day: TRUE 
F_T increases with follow-up within each dose: TRUE 
The caption states that the two schedules share the same prior means.

== 8. Standardized doses (11.7) ==
lambda = 0.5: d_lambda = 0.8077, 1.0903, 1.1538
lambda = 1.0: d_lambda = 0.8077, 1.0385, 1.1538
lambda = 2.0: d_lambda = 0.8077, 0.9615, 1.1538
At j=1 the value is d1/dbar = 0.8077 ; at j=J it is dJ/dbar = 1.1538 
The endpoints do not depend on lambda; only the middle dose moves.

== 9. FGM copula terms ==
P1 closed = 0.09493282 ; numerical = 0.09493282 ; diff = 3.25e-12
P2 closed = 0.09824389 ; numerical = 0.09824389 ; diff = 3.23e-12
F_ET = F_E F_T [1 + zeta (1-F_E)(1-F_T)] is the FGM copula of (11.11).

== 10. Tables 11.5-11.6 ==
Scenario  max true u (regime)      sum %Sel  sum #Pats  Rselect  Rtreat
S1       1d-3 (62.9)            99        71.4       0.82     0.54
S2       1d-1 (59.0)            100       71.6       0.85     0.75
S3       2d-3 (67.6)            100       71.7       0.81     0.54
S4       1d-1 (58.6)            99        71.6       0.80     0.69
S5       1d-2 (63.6)            99        71.6       0.74     0.54
S6       1d-3 (56.5)            98        71.1       0.76     0.62

Table 11.6 comparisons:
D1 - D2 Rselect: +0.04, +0.00, +0.03, +0.00, +0.09, +0.01 
D1 - D2 Rtreat : +0.09, -0.09, +0.06, -0.08, +0.06, +0.00 
D1 - Balanced Rselect: -0.03, +0.00, -0.02, +0.00, -0.03, -0.01 
D1 - Balanced Rtreat : +0.04, +0.24, +0.04, +0.18, +0.14, +0.07 
Design 1 Rselect >= Design 2 in all six scenarios: TRUE 
Design 1 Rtreat > balanced in all six scenarios: TRUE 
Design 2 Rtreat > Design 1 in scenarios: 2,4 ; not uniformly superior.

Done. No trinary model was fit; no MCMC/Gibbs sampler was run;
no generalized-gamma/copula model was fit; no trial was simulated.
Table values are transcribed and checked for arithmetic and internal consistency.
```

### 11.5.2 输出里的六个数

1. **三个 MTD 的比值 7**：2100/300=7。这个比值没有临床意义，因为三个 MTD 的单位不同；它只用来强调“数字不可直接比较”。
2. **Table 11.3 最大绝对差 0.046**：用 (11.6) 与拟合系数复算 25 个格点，与印刷值最多差 0.046 分（0–100 尺度）。这不是“精确复现”，而是四舍五入与拟合误差范围内的吻合。
3. **$U(2,4.5)=65.50$**：与书中 65.5 一致。
4. **$\Phi(-1)=.1587$、$\operatorname{logit}^{-1}(-1)=.2689$**：只有 probit 与书中“约 0.15”相符，因此模拟应采用 probit 链接（问题 113）。
5. **FGM 闭式与数值积分差 $3.2\times10^{-12}$**：说明 (11.11) 的删失项公式与 copula 定义在数值上一致。
6. **设计 1 的 $R_{select}$ 全部 ≥ 设计 2；$R_{treat}$ 全部 > 平衡设计**：与 Table 11.6 的结论一致。

### 11.5.3 复算没有做什么

- 没有从原始受试者数据重新估计任何后验；
- 没有验证 Table 11.1/11.2 的模拟选中比例（那需要拟合模型并重复 3000 次）；
- 没有验证 Table 11.5/11.6 的 3000 次模拟结果，只核对了表内算术与比较方向；
- 没有验证广义 gamma 的拟合优度或 copula 的关联参数后验。

这些“没有做”必须明说：把转录值当作复算值，会把“抄表”伪装成“重现”。

---

## 11.6 本章小结与设计选择

### 11.6.1 三条主线

1. **方案是独立维度**。同一个药、同一个总剂量，改变给药日程可以改变 MTD、毒性和疗效。把方案压成“总剂量”再排序，会犯吉西他滨事故那样的外推错误。
2. **结局类型决定工具**。三分结局用“概率 + 门控 + 动态借用”；二维事件时间用“效用曲面 + 边际模型 + copula + 后验平均效用”。两者共享“可接受集 + 自适应分配”的骨架，但目标函数不同。
3. **方案间是否嵌套决定算法**。非嵌套：设计 1 两阶段或设计 2 贪心；嵌套：二维不跳级递增。嵌套时“递增”同时关乎剂量与方案；非嵌套时“递增”只在方案内有意义。

### 11.6.2 选择表

| 情形 | 推荐 | 理由 |
|---|---|---|
| 三分结局、方案间无排序、样本量小 | 11.2 算法 | 方案内先递增，避免早期冷落某个方案；门控控制风险 |
| 事件时间、方案非嵌套、希望最终选对 | 设计 1 | 阶段 1 保证每个方案最小样本量；阶段 2 全局优化 |
| 事件时间、方案非嵌套、资源极少、接受贪心风险 | 设计 2 | 简单、计算快；但可能卡在次优方案 |
| 事件时间、方案嵌套 | 二维不跳级 + 全局 $u$ 最大化 | 方案与剂量同向，能利用随机序 |
| 死亡/终止随访常见 | 半竞争风险扩展 | 区分致死与非致死毒性，避免把死亡简单删失 |
| 中间剂量可能最优 | 参数化标准化剂量 (11.7) | 让中间剂量的位置可由 $\lambda$ 调整 |
| 疗效评估间隔较长 | 区间删失似然 | 不能把评估时刻当真实疗效时间 |

### 11.6.3 与前后章的联系

- **第 4 章**：EffTox 的三分结局与可接受性等值线是 11.2 的直接前身；11.2 把“剂量”扩展成“剂量 × 方案”。
- **第 6 章**：效用设计的一般框架（$U(y)$、后验平均效用、AR）在 11.3 被推广到二维连续事件时间。
- **第 8 章**：参数化标准化剂量 (11.7) 与联合用药的剂量标准化同源；本章把它用于方案效应。
- **第 10 章**：多周期动态治疗方案处理“同一患者在不同周期接受不同剂量”；本章处理“同一患者只接受一个（剂量，方案）组合，但方案本身是多维的”。两者都在扩展“剂量”的定义。
- **下一章**：第 12 章处理退出（dropout），即“患者的疗效信息可能缺失”；这与 11.3 的区间删失、半竞争风险是同一类“不完整观测”问题的另一个方向。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　三个 MTD 为什么不能直接比大小</div>
<p>某核苷类似物在三种方案下的 MTD 分别为 2100 mg/m²（单次推注）、1000 mg/m²/周（每周一次连续三周）、300 mg/m²/次（第 1、3、5 周每周两次）。有人说“300 最小，所以这个方案最安全”。请指出这句话至少错了两处，并给出一个正确的比较口径。</p>
<details><summary>展开答案</summary>
<div><p><strong>错处一：单位不同。</strong>2100 是单次推注剂量，1000 是每周剂量，300 是单次剂量；三个数字不在同一尺度上。把它们排成 2100 &gt; 1000 &gt; 300，等于把“每次多少”与“每周多少”混在一起。</p>
<p><strong>错处二：MTD 是方案特异性的。</strong>300 mg/m²/次 的方案在 35 天内给药 6 次（第 1、3、5 周各两次），总剂量 1800 mg/m²；单次 2100 的方案只给 1 次。总剂量与给药密度都不同，不能因为“单次数字小”就说更安全。</p>
<p><strong>正确口径：</strong>在同一方案内比较剂量；跨方案比较时，要同时报告单次剂量、给药间隔、总剂量、覆盖天数与剂量强度，并用同一毒性定义下的观测毒性率比较。最稳妥的是把方案作为模型的一个维度，让数据估计每个 $(j,m)$ 的毒性概率，而不是先验地排序。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　吉西他滨事故的统计教训</div>
<p>吉西他滨 allo-SCT 试验前 24 例在旧方案（第 −8、−3 天各给 $d/2$）下没有观察到毒性。研究者把方案改成第 −8、−6、−3 天各给 $d/3$，结果前两例出现严重皮肤毒性，试验中止。请回答：(a) 为什么“前 24 例无毒性”不能支持新方案的安全性？(b) 如果设计把方案作为显式维度，新方案的最低剂量会继承旧方案的“安全”结论吗？</p>
<details><summary>展开答案</summary>
<div><p><strong>(a)</strong> 前 24 例的“无毒性”是在旧方案下、且 CRM 持续升剂量后观察到的。到第 24 例时，剂量可能已接近旧方案的 MTD。改变给药日程会改变剂量–毒性曲线；旧方案的数据不能外推到新方案。这是“用旧方案的数据支持新方案的决策”的外推错误，不是研究者“运气不好”。</p>
<p><strong>(b)</strong> 不会。若方案 $m$ 是模型中的独立维度，新方案有自己的 $\alpha_{0,m}$、自己的 $\gamma_{k,m}$ 与自己的后验；旧方案的数据只能通过共享的剂量效应 $\gamma$ 或层次结构间接借用，不能直接把“旧方案最低剂量安全”复制到新方案。设计应把新方案的最低剂量当作“未试过”的起点，重新观察。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　三分结局的概率换算</div>
<p>设 probit 链接，$\alpha=-1.0$、$\beta=0.5$。用 $\Phi(-1)=.1587$、$\Phi(.5)=.6915$ 计算 $\pi_2,\pi_1,\pi_0$。若改用 logit 链接且 $\alpha,\beta$ 数值不变，三个概率会变成多少？哪一个链接与书中“$\alpha_0=-1$ 对应约 0.15 的毒性概率”相符？</p>
<details><summary>展开答案</summary>
<div><p>probit：$\pi_2=\Phi(-1)=.1587$；$\pi_1=\Phi(.5)-\Phi(-1)=.6915-.1587=.5328$；$\pi_0=1-\Phi(.5)=.3085$。三者合计 1。</p>
<p>logit：$\pi_2=\operatorname{logit}^{-1}(-1)=.2689$；$\pi_1=\operatorname{logit}^{-1}(.5)-\operatorname{logit}^{-1}(-1)=.6225-.2689=.3536$；$\pi_0=1-.6225=.3775$。合计 1，但 $\pi_2$ 是 .269，不是 .15。</p>
<p>因此书中“约 0.15”对应 probit；若模拟真的用 logit，$\alpha_0=-1$ 的毒性概率应是 .269。原书没有明写链接，这是从数值反推的结论（问题 113），不是原文声明。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　动态借用中的 $\sigma^2$ 与 $\gamma$</div>
<p>(a) 在 (11.1) 中，若 $\sigma^2\to0$，$\alpha_{j,m}$ 会变成什么？若 $\sigma^2$ 很大，模型对“剂量–方案交互”的态度如何？(b) 若 $\gamma=0$，剂量还有效应吗？(c) 为什么每个方案要有自己的 $\alpha$ 链，而不是所有方案共用一条？</p>
<details><summary>展开答案</summary>
<div><p><strong>(a)</strong> $\sigma^2\to0$ 时，$\alpha_{j,m}$ 几乎确定地等于 $\alpha_{j-1,m}+\gamma(x_j-x_{j-1})$，即一条由 $\alpha_{0,m}$ 与 $\gamma$ 决定的直线；相邻剂量之间没有随机偏离，借用极强、曲线极平滑。$\sigma^2$ 很大时，相邻剂量可以大幅偏离，模型允许每个 $(j,m)$ 有自己接近独立的 $\alpha$，即允许剂量–方案交互。</p>
<p><strong>(b)</strong> 若 $\gamma=0$，$\alpha_{j,m}$ 的均值不随剂量变化，剂量对毒性链接没有系统性效应；但随机项仍可造成波动。实际中 $\gamma>0$ 是“剂量越高越毒”的骨架。</p>
<p><strong>(c)</strong> 因为方案之间没有排序，且方案可能质性不同；共用一条链会强制所有方案共享同一个剂量–毒性斜率与起点，等于把方案差异抹掉。每条方案自己的链保留方案特异性，$\sigma^2$ 只控制链内平滑度，不控制链间差异。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　自适应截点的方向</div>
<p>取 $N_0=10$、$N=40$、$p_{k,a}=.05$、$p_{k,b}=.18$。按自适应截点公式计算 $p_k(10)$、$p_k(20)$、$p_k(30)$、$p_k(40)$。为什么 $p_T$ 随 $n$ 增大而变严，反而更保护患者？</p>
<details><summary>展开答案</summary>
<div><p>$p_k(n)=.05+\frac{n-10}{30}(.18-.05)$。所以 $p_k(10)=.05$、$p_k(20)=.0933$、$p_k(30)=.1367$、$p_k(40)=.18$。</p>
<p>$p_T$ 是“$\Pr(\pi_2\le\bar\pi_T\mid\mathcal D_n)>p_T$”中的后验概率阈值。$p_T$ 越大，要求“毒性不超过上限”的后验证据越强；也就是在试验后期，仅当数据更有力地证明安全时，才继续把该组合留在可接受集。早期放宽是为了不让小样本的偶然波动过早关闭所有组合；后期收紧是因为已有更多数据，应该用更严的标准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　用 Table 11.1 找 S2 的目标</div>
<p>Scenario 2 的疗效与毒性真值如下：方案 1 的 d1–d4 疗效 .18/.23/.24/.27、毒性 .01/.01/.02/.02；方案 2 的疗效 .24/.27/.33/.40、毒性 .01/.01/.02/.03；方案 3 的疗效 .33/.40/.44/.60、毒性 .01/.02/.03/.10。门控为疗效 ≥.30、毒性 ≤.20。问：(a) 哪些组合可接受？(b) 目标是谁？(c) 若把毒性上限改成 .05，目标会变吗？</p>
<details><summary>展开答案</summary>
<div><p><strong>(a)</strong> 疗效 ≥.30 且毒性 ≤.20 的组合：方案 1 全部不满足疗效（最高 .27）；方案 2 的 d3（.33,.02）与 d4（.40,.03）可接受；方案 3 的 d1（.33,.01）、d2（.40,.02）、d3（.44,.03）、d4（.60,.10）可接受。</p>
<p><strong>(b)</strong> 在可接受组合中疗效最高的是方案 3 的 d4：.60，毒性 .10。目标 $(4,3)$。</p>
<p><strong>(c)</strong> 毒性上限 .05 时，方案 3 的 d4 毒性 .10 被排除；剩下的最高疗效是方案 3 的 d3 .44（毒性 .03）或方案 2 的 d4 .40（毒性 .03）。目标变为 $(3,3)$。这说明目标对毒性上限敏感，门控不是“固定不变的真理”，而是医生偏好的量化。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　Table 11.2 的合计与“不确定性”</div>
<p>Table 11.2 中 S1 的选中比例合计 96.8%，S2 99.2%，S3 99.1%，S4 99.8%。原书说“不确定性试验比例 &lt;3%”。能否据此断言 S1 的不确定性试验比例就是 3.2%？为什么？</p>
<details><summary>展开答案</summary>
<div><p>不能。100−96.8=3.2% 是“未选中任何列出的组合”的总缺口，它至少包含两类：<strong>(i)</strong> 选中了非目标组合的试验；<strong>(ii)</strong> 因 $\mathcal A_n=\emptyset$ 提前停止、没有选任何组合的试验。Table 11.2 只列出各组合的选中比例，没有把 (i) 与 (ii) 拆开，所以 3.2% 不是“不确定性试验比例”的估计。</p>
<p>原书的“&lt;3%”是一个上界式陈述：所有未列出的比例总和小于 3%（S1 是 3.2%，略高于 3%，口径上也有出入）。要得到真正的不确定性比例，需要另设一列“无结论”并报告其频率。这是报表口径问题（问题 115）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　手算效用曲面</div>
<p>用 (11.6) 与 $c_1=.0631$、$c_2=.1088$、$b_1=9.3557$、$b_2=-7.8677$、$b_3=.5301$，计算 $U^o(2,4.5)$、$U_{\max}$、$U_{\min}$ 与 $U(2,4.5)$。与 Table 11.3 的 65.5 比较。</p>
<details><summary>展开答案</summary>
<div><p>$e^{-c_1 2}=e^{-.1262}=.8814$；$e^{-c_2 4.5}=e^{-.4896}=.6129$；$e^{-c_1 2-c_2 4.5}=e^{-.6158}=.5403$。</p>
<p>$U^o(2,4.5)=9.3557(.8814)+(-7.8677)(.6129)+.5301(.5403)=8.246-4.822+.286=3.710$。</p>
<p>$U_{\max}=U^o(0,12)=9.3557-7.8677e^{-1.3056}+.5301e^{-1.3056}$。$e^{-1.3056}=.2710$；所以 $U_{\max}=9.3557-2.132+.144=7.368$。$U_{\min}=U^o(12,0)=9.3557e^{-.7572}-7.8677+.5301e^{-.7572}$；$e^{-.7572}=.4690$；$U_{\min}=4.388-7.868+.249=-3.231$。</p>
<p>$U(2,4.5)=100(3.710-(-3.231))/(7.368-(-3.231))=100(6.941/10.599)=65.49$。与 65.5 差 0.01，属于四舍五入。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　标准化剂量的端点</div>
<p>对 $d=(140,180,200)$，用 (11.7) 计算 $\lambda=.5,1,2$ 时的 $d^\lambda_1,d^\lambda_2,d^\lambda_3$。为什么端点不随 $\lambda$ 变？$\lambda=2$ 时中间剂量为什么反而更小？</p>
<details><summary>展开答案</summary>
<div><p>$\bar d=520/3=173.333$；$d_1/\bar d=.8077$，$d_3/\bar d=1.1538$。中间项：$((180-140)/(200-140))^\lambda=(2/3)^\lambda$；乘以 $(60/173.333)=.3462$。</p>
<p>$\lambda=.5$：$(2/3)^{.5}=.8165$，中间增量 $.2825$，$d^\lambda_2=.8077+.2825=1.0902$（R 打印 1.0903，四舍五入）。$\lambda=1$：增量 $.2308$，$d^\lambda_2=1.0385$。$\lambda=2$：$(2/3)^2=.4444$，增量 $.1538$，$d^\lambda_2=.9615$。</p>
<p>端点处 $(d_j-d_1)/(d_J-d_1)$ 分别为 0 与 1，取任何 $\lambda$ 次幂仍是 0 与 1；所以端点只由 $d_1/\bar d$、$d_J/\bar d$ 决定。$\lambda>1$ 把中间剂量压向低端，$\lambda<1$ 把它推向高端；这就是 $\lambda$ 控制“中间剂量相对位置”的含义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　FGM copula 的独立特例</div>
<p>令 $\zeta=0$。写出 $F_{E,T}$、$\bar F_{E,T}$、$f_{E,T}$ 与 (11.10) 四行，并说明为什么此时四行就是“边际乘积”。再用 $\zeta=0$ 检查 R 脚本第 9 节的 P1/P2 闭式会退化成什么。</p>
<details><summary>展开答案</summary>
<div><p>$\zeta=0$ 时 $F_{E,T}=F_E F_T$，$\bar F_{E,T}=\bar F_E\bar F_T$，$f_{E,T}=f_E f_T$。似然四行变为：$f_E f_T$；$f_E\bar F_T$；$\bar F_E f_T$；$\bar F_E\bar F_T$。这正是独立联合分布的四行。</p>
<p>P1 退化为 $\bar F_E(a)f_T(y_T)$（因为 $1-\zeta F_E(a)(1-2F_T)=1$）；P2 退化为 $\bar F_T(y_T)\{F_E(3)-F_E(1)\}$（因为 $1+\zeta F_T(y_T)(\cdots)=1$）。R 脚本在 $\zeta=.5$ 时给出 P1=.0949、P2=.0982；若把 $\zeta$ 设为 0，闭式就只剩边际乘积，数值积分也应得到同样结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.11　设计 1 的阶段 1 条件</div>
<p>某方案 $m$ 下 $c=3$、$\Delta_1=2$。当前 $n(j^{opt}(m),m)=8$，其他可接受剂量的最大样本量为 5。按 (11.12)，下一例应继续治于 $j^{opt}(m)$，还是转入方案内 AR？若其他剂量的最大样本量为 2 呢？</p>
<details><summary>展开答案</summary>
<div><p>(11.12) 的门槛是“最优剂量样本量 ≥ 其他可接受剂量最大样本量 + $\Delta_1 c$”。$\Delta_1c=6$。</p>
<p>第一种：$8<5+6=11$，不等式不成立，继续治于 $j^{opt}(m)$（贪心阶段）。</p>
<p>第二种：$8<2+6=8$，也不成立（严格小于；若 $n=8$、其他=2，则 $8=8$，不等式成立，转入 AR）。所以边界要按“≥”判断：$n=8$ 且其他最大为 2 时，正好达到门槛，可以开始在方案内按 $u$ 比例 AR。</p>
<p><strong>注意：</strong>这里的“其他可接受剂量”只算 $\mathcal A^*$ 内的剂量；不可接受剂量不进入比较。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.12　区间删失与半竞争风险</div>
<p>(a) 为什么不能把区间删失的疗效时间直接取“评估时刻的中点”？(b) 在半竞争风险模型里，若患者在出现疗效前死亡，为什么把 $Y_E$ 设为 $+\infty$ 而不是简单删失？</p>
<details><summary>展开答案</summary>
<div><p><strong>(a)</strong> 因为真实疗效时间在 $(a_{l-1},a_l]$ 内未知，取中点只是一个人为点估计，会低估不确定性，并可能系统性地把“慢疗效”与“快疗效”混在一起。区间似然用 $P^{(1)}$/未完的 $P^{(2)}$ 对整个区间积分，保留了“事件在区间内某处发生”的全部信息。</p>
<p><strong>(b)</strong> 简单删失会把“死亡”当作“未观察到疗效”，与“随访结束但可能以后出现疗效”混为一谈；两者的临床含义完全不同。把 $Y_E$ 设为 $+\infty$ 且 $\delta_E=1$，等于在扩展样本空间里明确记录“疗效永远不会发生”，并用 $U^+(y_E,y_T)$ 对死亡额外折减。这样死亡与“删失但可能有效”在似然与效用中都被区分开。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 治疗方案（剂量，方案） | regime $(j,m)$ | 剂量档 $j$ 与给药方案 $m$ 的组合；本章的决策单位 |
| 给药方案 | schedule | 给药的时程与间隔，如 1 天推注 vs 2 天分次 |
| 总剂量 | total dose | 一个周期内各次剂量之和；不能单独决定 MTD |
| 剂量强度 | dose intensity | 总剂量/覆盖天数；粗糙指标，不是 MTD |
| 三分结局 | trinary outcome | $N/E/T$ 三格互斥结局 |
| 动态借用 | dynamic borrowing | 用相邻低剂量的 $\alpha$ 作为下一档的先验中心 |
| 比例优势 | proportional odds | $\beta=\delta+\alpha$ 的链接值结构 |
| 门控 | gate | 可接受性必须同时通过疗效与毒性两条概率条件 |
| 自适应截点 | adaptive cutoff | $p_k(n)$ 随样本量增大而变严 |
| 可接受集 | acceptable set $\mathcal A_n$ / $\mathcal A^*$ | 通过门控的组合集合 |
| 目标组合 | target regime | 可接受集中疗效最高（或效用最大）者 |
| 效用曲面 | utility surface | $U(y_E,y_T)$ 在二维时间上的取值 |
| 提炼效用 | elicited utility $U^{(e)}$ | 医生对每个子矩形直接给出的数值 |
| 拟合效用 | fitted utility $\hat U$ | 用 (11.6) 拟合后的曲面值 |
| 参数化标准化剂量 | parametrically standardized dose | (11.7) 定义的 $d^\lambda_{k,j}$ |
| 广义 gamma 回归 | generalized gamma regression | 形状与尺度都随剂量/方案变化的 gamma 模型 |
| 形状参数 | shape parameter $\phi_{k,1}$ | 控制 gamma 分布形态 |
| 尺度参数 | scale parameter $\phi_{k,2}$ | 控制 gamma 分布的时间尺度 |
| copula | copula | 用边际与关联参数构造联合分布 |
| FGM copula | Fattal–Gumbel–Morgenstern copula | $C(u,v)=uv\{1+\zeta(1-u)(1-v)\}$ |
| 关联参数 | association parameter $\zeta$ | 控制疗效与毒性时间的关联，范围 $[-1,1]$ |
| 区间删失 | interval censoring | 事件发生在某个评估区间内但具体时刻未知 |
| 右删失 | right censoring | 随访结束时事件尚未发生 |
| 半竞争风险 | semi-competing risks | 死亡删失疗效，但疗效不删失死亡 |
| 致死毒性 | fatal toxicity $\delta_{TD}$ | 死亡或终止随访，删失 $Y_E$ |
| 非致死毒性 | non-fatal toxicity $\delta_{TA}$ | 毒性发生后仍可继续随访 |
| 嵌套方案 | nested schedules | $\gamma_{k,1}<\cdots<\gamma_{k,M}$，方案与剂量同向 |
| 不跳级 | do-not-skip | 递增时不能跳过未试过的剂量或相邻组合 |
| 自适应随机化 | adaptive randomization (AR) | 按后验效用比例分配患者 |
| 后验平均效用 | posterior mean utility $u(\rho,\mathcal D)$ | 决策的目标函数 |
| 选中比例 | selection percentage | 模拟中最终选中某方案的比例 |
| 受治患者数 | number of patients treated | 模拟中平均分配到某方案的患者数 |
| $R_{select}$ / $R_{treat}$ | — | 原书用于比较设计的汇总指标；本章未给定义 |

---

## 易错点

1. **把三个 MTD 当同一尺度比大小。** 错在忽略单位（单次、每周、单次）与方案结构；正确做法是同一方案内比剂量，跨方案比同一毒性定义下的观测率。
2. **用总剂量代替方案。** 3000 mg/m² 的每周方案可能比 2100 mg/m² 的单次推注更易耐受；总剂量不是毒性排序的充分统计量。
3. **以为前 24 例无毒性可以外推到新方案。** 旧方案的数据不能支持新方案的剂量决策；方案必须作为显式维度。
4. **把 $\alpha_0=-1$ 当成 logit。** 若用 logit，毒性概率是 .269；只有 probit 给 .1587，才与书中“约 0.15”相符。
5. **把 $\psi_E$ 当成 $\pi_1$。** $\psi_E$ 是“$\pi_1$ 超过下限”的后验概率，是证据强度；$\pi_1$ 是疗效概率本身。
6. **以为 Table 11.1 每个情景只有一个粗体目标。** S3 与 S4 各有两个并列最优；粗体标了两个格。
7. **把 Table 11.2 的 100−合计当成“不确定性比例”。** 缺失同时包含“选中非目标”和“无结论”，不能拆分。
8. **把 Table 11.5 的患者数总和当 72。** 总和约 71.1–71.7，是提前停止或未满 72 例的结果，不是表格算错。
9. **把“真实效用”与“选中比例”混为一谈。** 前者是设计要最大化的目标，后者是算法在模拟中选中它的频率。
10. **把 $R_{select}$ 当成“选中某一个指定最优方案的比例”。** S1 两个最优合计 73%，$R_{select}$ 却是 .82，二者不是同一口径；原书未给定义。
11. **以为设计 1 的 $R_{treat}$ 全面优于设计 2。** S2、S4 设计 2 更高；设计 1 的优势主要在 $R_{select}$。
12. **把平衡设计的高 $R_{select}$ 当作“好设计”。** 平衡设计的 $R_{treat}$ 明显更低，大量患者被分到低效用方案，伦理上不可取。
13. **以为 $\gamma$ 的集中先验“信息性过强、数据不能更新”。** 在 $[.8,1.2]$ 内的小变化就足以改变后验平均效用；集中是为了防止把剂量效应误判为方案效应。
14. **把 $\gamma_{k,m}$ 的大小当成方案优劣的排序。** 非嵌套时 $\gamma$ 没有跨方案排序；嵌套时才有 $\gamma_{k,1}<\cdots<\gamma_{k,M}$。
15. **把 $y_T$ 解释成“毒性等级”。** 这里 $y_T$ 是毒性事件时间；越大表示越晚发生，不是越轻。
16. **把区间删失当右删失或取中点。** 区间似然要对整个 $(a_{l-1},a_l]$ 积分；取中点会低估不确定性。
17. **把 FGM 的 $\zeta=0$ 当成负相关。** $\zeta=0$ 是独立；负 $\zeta$ 才是负关联，范围是 $[-1,1]$。
18. **在半竞争风险中把死亡简单删失。** 死亡应编码为 $Y_E=+\infty$ 并用 $U^+$ 额外折减，否则与“删失但可能有效”混同。
19. **把设计 1 阶段 1 的 AR 条件方向弄反。** 条件是比较“最优剂量样本量”与“其他可接受剂量最大样本量 + $\Delta_1c$”；不是反过来的“差距小于”。
20. **以为嵌套方案可以任意二维跳级。** 只能走向 $(j+1,m)$、$(j,m+1)$、$(j+1,m+1)$；不能跳过未试的相邻组合。
21. **把 Table 11.3 的拟合值当成精确匹配。** 最大绝对差 0.046；这是拟合与四舍五入的误差，不是逐格插值。
22. **把 Table 11.4 的先验均值当成后验。** 它是专家先验，且同一总剂量的 1 天/2 天方案先验相同，是假设而非数据结论。
23. **把 Table 11.1/11.2 当成 γ-分泌酶试验的实际观测。** 它们是四个假设真值情景与模拟结果；试验本身是设计来源。
24. **把 Table 11.5/11.6 当成本教程的模拟输出。** 本教程只转录并核对算术，没有重跑 3000 次模拟；真实事件时间服从对数正态也是原书模拟设定。
25. **以为“方案效应”一定单调。** FEC、舒尼替尼、达沙替尼、依托泊苷的方向各不相同；模型必须允许非单调与质性差异。

---

## 原书问题（112–120）

**112. $\bar\pi_E$ 的符号。** 11.2 节写“$\bar\pi_E=.30$”，但疗效是下限，按定义应是 $\underline\pi_E=.30$。R 脚本按“$\pi_E\ge.30$”处理；Table 11.1 的粗体目标也只在“疗效 ≥.30”下成立。这是排版符号错误，不是设计错误。

**113. 链接函数没有明写。** 正文说 $\alpha_0=-1$ 对应“约 0.15”的毒性概率，但 logit 给 .269，probit 给 .1587。由数值反推，模拟应采用 probit；原书未在示例参数处明确写“probit”。读者若按 logit 复算，会得到不同的 $\pi_0,\pi_1,\pi_2$。

**114. $U_{\max},U_{\min}$ 的下标。** (11.6) 下方写 $U_{\max}=U^o(y_{R,\min},y_{T,\max})$、$U_{\min}=U^o(y_{R,\max},y_{T,\min})$，其中 $y_R$ 应为 $y_E$。这是明显的下标笔误；R 脚本按 $y_E$ 计算，复现 Table 11.3。

**115. Table 11.2 的合计与“不确定性 &lt;3%”。** S1–S4 的选中比例合计分别为 96.8、99.2、99.1、99.8，缺失部分既包含“选中非目标”也包含“无结论”；原书没有拆分，且 S1 的 3.2% 已略高于“&lt;3%”。不能把 100−合计直接当作不确定性比例。

**116. $\psi_E$ 与 $\pi_1$ 的混用。** 目标组合定义为“$\mathcal A_n$ 中 $\pi_1$ 最高者”，但算法在选择与分配时用 $\psi_E$（后验证据概率）。两者在数据充分时接近，在小样本、后验分散时可能排序不同。原书没有说明为何可以互换。

**117. $R_{select}$ / $R_{treat}$ 的定义与括号。** 本章没有给出这两个汇总指标的正式定义；Table 11.6 的 $R_{select}$ 后括号 $(1),(2),(3),(0)$ 也没有解释。不能把括号当成“最优方案个数”或“并列数”的确定含义；只能按正文的三条定性结论阅读。

**118. Table 11.3 文本中的 $\hat b_1$ 重复。** 原书写 $\hat U=U(y_{mid}\mid\hat c_1,\hat c_2,\hat b_1,\hat b_1,\hat b_3)$，第二个 $\hat b_1$ 应为 $\hat b_2$。由参数顺序 $(c_1,c_2,b_1,b_2,b_3)$ 与拟合值可确认这是笔误。

**119. Table 11.4 的方案记号与“先验相同”。** 表题用 $\rho=(-2,d)$ 与 $(( -3,-2),d)$，而正文为方便已把给药日变换成 $(0,1)$、移植在第 3 天；两套记号并存。表题还声明同一总剂量的两种方案先验均值相同；这是**先验假设**，不是数据结论，也不等于“方案无差异”的后验结论。

**120. Table 11.1 的粗体与疗效非单调。** 表题说粗体是“最优组合”，但 S3/S4 各有两个并列最优；同时 S1/S3/S4 的疗效在剂量方向上并非每一步都非降（先升后降），表内没有标注。读者若按“粗体唯一”或“疗效单调”阅读，会误判目标与模型假设。

---

## 复习清单

- [ ] 我能说出“剂量”“总剂量”“剂量强度”“给药方案”四个概念的区别，并解释为什么三个 MTD 不能直接比大小。
- [ ] 我能复述吉西他滨 allo-SCT 事故的经过，并指出它暴露的是“方案未作为显式维度”的设计缺陷。
- [ ] 我能举出至少三个方案效应方向相反的例子（FEC、舒尼替尼、达沙替尼、依托泊苷）。
- [ ] 我能写出三分结局的两种参数化（原书未编号），并说明 $\alpha$ 与 $\beta$ 各控制什么。
- [ ] 我能写出 (11.1)–(11.2) 的动态借用模型，并解释 $\sigma^2$、$\gamma$、$\alpha_{0,m}$ 的作用。
- [ ] 我能写出 (11.3) 的似然，并解释三个指数的含义。
- [ ] 我能解释 (11.4)/(11.5) 的两条门控，以及为什么 $\psi_E$ 不是 $\pi_1$。
- [ ] 我能写出自适应截点公式（原书未编号），并说明它随 $n$ 增大的方向。
- [ ] 我能复述 11.2 算法的四步，并解释为什么先方案内递增、再全局选择。
- [ ] 我能从 Table 11.1 独立找出 S1–S4 的目标，并说明 S3/S4 为什么有两个。
- [ ] 我能解释 Table 11.2 的合计为什么不是 100%，以及为什么不能把缺口全算作“不确定性”。
- [ ] 我能复述效用提炼五步，并说明步骤 3 的两个单调方向。
- [ ] 我能写出 (11.6)，并用系数手算 $U(2,4.5)\approx65.5$。
- [ ] 我能解释 $b_2<0<b_1$、$b_2<-b_3<b_1$、$c_1,c_2>0$ 各自保证什么。
- [ ] 我能写出 (11.7)，并说明 $\lambda$ 只改变中间剂量、不改端点。
- [ ] 我能写出 (11.8)–(11.9)，并说明形状与尺度参数如何随剂量/方案变化。
- [ ] 我能写出 FGM copula (11.11) 与联合 pdf、联合生存函数、删失积分。
- [ ] 我能写出似然 (11.10) 的四行，并解释每一行对应哪种删失组合。
- [ ] 我能写出区间删失的 $P^{(1)}$ 与 $P^{(2)}$，并说明它们各自对应毒性已观察/未观察。
- [ ] 我能写出可接受性门控，并说明 $t^{ref}_E,t^{ref}_T$ 的作用。
- [ ] 我能复述设计 1 的阶段 1 与阶段 2，并解释 (11.12)/(11.13) 的不平衡控制。
- [ ] 我能说出设计 2 与设计 1 的区别，以及设计 2 的失败模式。
- [ ] 我能解释嵌套方案为什么可以用二维不跳级递增，并说出三个允许的相邻组合。
- [ ] 我能解释半竞争风险中 $\delta_{TD}$、$\delta_{TA}$、$Y_E=+\infty$ 与 $U^+$ 的作用。
- [ ] 我能解释 $\gamma_{k,m}$ 的集中先验为什么不是“过强”，以及它防止什么误判。
- [ ] 我能读懂 Table 11.5 的三行（真实效用、选中比例、受治患者数），并说明它们不能互相替代。
- [ ] 我能复述 Table 11.6 的三条结论：设计 1 vs 设计 2、设计 1 vs 平衡、平衡设计的伦理问题。
- [ ] 我能指出本章至少五个符号/口径问题（112–120），并说明它们不影响哪些结论。

> **下一讲**：[第 12 章　处理退出](12-dropouts.html) —— 当患者的疗效信息因退出而缺失时，剂量探索算法怎样校正？下一讲把“不完整观测”从事件时间删失推进到信息性缺失。
