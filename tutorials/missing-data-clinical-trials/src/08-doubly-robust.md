# 第 8 章　双重稳健估计

> 本章作者：Belinda Hernández、Ilya Lipkovich、Michael O'Kelly。原书印刷页 369–408（PDF 物理页 401–440），40 页，全书最后一章。
>
> 第 7 章的办法是：承认缺失机制不可识别，然后把「不可识别的部分」写成一个可以明说的假设——CR、J2R、δ。这一章换一条路：**不去猜缺失机制，而是让估计量对「模型写错」这件事不敏感**。它的承诺是：缺失模型与填补模型，只要有一个写对，估计就相合。
>
> 这句话经常被读成「双重稳健可以对付 MNAR」。**不是。** DR 仍然是 MAR 方法；它稳健的是「模型设定」，不是「缺失机制」。这一讲最后一节专门讲这一点（教学补充）。
>
> 全章的组织：先用表 8.1 的九个人讲清 IPW 在做什么（8.2），再把增广项加上去、证明「两次机会」（8.3），然后完整拆开 Vansteelandt 四步法（8.4），最后用躁狂症与失眠症两个数据集收尾（8.5）。
>
> **数据说明**：原书三个示例数据集没有公开受试者级数据。本讲所有模拟数字都标为「**教学构造**」，不能与书上数字逐位对照。`code/chapter-08.R` 已实际运行（R 4.6.0，2026-10-21），输出原样贴在文中。

## 学习目标

读完这一讲，你应该能够：

1. 说出 DR 估计量用到的三个模型，以及「两次机会」具体指哪两个模型；
2. 用表 8.1 的九个受试者手算 IPW 估计，并解释完整病例均值为什么偏高；
3. 写出 IPW 的估计方程（式 8.2、8.3），说明相合性只依赖哪一个模型；
4. 列出 IPW 的三条局限，并解释「权重截断可以、删除极端权重不行」的理由；
5. 写出 DR 估计方程（式 8.4）的两项，指出哪一项是增广、它为什么期望为零；
6. 从式 (8.5) 推到式 (8.6)，指出 MAR 在推导的哪一步被用上；
7. 说明「DR 无偏」在有限样本里是什么意思，以及两个模型都错时会发生什么；
8. 把协变量分成 Z 与 F，并判断一个既关心又预测缺失的变量该放哪边；
9. 复述 Vansteelandt 四步法，说明第 2 步加权、第 3 步不加权的原因；
10. 证明式 (8.8) 的第一项在拟合值处恒为零，并由此把 DR 概括成「先在全集上做 IPW，再投影到 Z」；
11. 写出纵向缺失模型的逐访视结构、连乘权重，以及 $\sqrt{\hat\pi_{ij}}$ 合并的来历；
12. 解释为什么「把 $m^*$ 当真数据」的标准误会小到不能用，并说出自助法要重抽什么；
13. 判断自助样本数 B 是否够用（变异系数法），并说出 B 太小的后果；
14. 说出 DR 方法对缺失模式的硬性要求，以及它在什么情况下不如 MI；
15. 区分「对模型误设稳健」与「对缺失机制稳健」，并说明 DR 在 E9(R1) 框架里的位置。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| MAR / MNAR | 第 1 讲 1.1.3 | 缺失是否依赖**未观测**的结局。 |
| 可用病例与完整病例分析 | 第 1 讲、第 3 讲 | 只用在某次访视仍被观测的人；MAR 下通常有偏。 |
| MMRM | 第 5 讲 | 极大似然，不填补，用协方差借信息。 |
| 多重填补与 Rubin 规则 | 第 6 讲 | 填补、分析、合并三步；$T=W+(1+1/M)B$。 |
| PMM 与识别性约束 | 第 7 讲 | MNAR 下参数不可识别，必须外加假设。 |
| logistic 回归与加权最小二乘 | 一般统计训练 | 本讲第 2 步用的就是这两样。 |
| 自助法 | 一般统计训练 | 有放回重抽，用经验分布近似抽样分布。 |

本章的记号（沿用原书，另加几个）：

| 记号 | 含义 |
|---|---|
| $i=1\ldots N$ | 受试者 |
| $j=1\ldots t$ | 访视（本章的纵向部分 $t=5$） |
| $y_i$ | 结局（或第 $j$ 次访视的结局 $y_{ij}$） |
| $r_i$ | 观测指示：$y_i$ 被观测到取 1，否则 0 |
| $\pi_i$ | 被观测到的概率；$\hat\pi_i$ 是它的估计 |
| $\mathbf{W}_i=(\mathbf{X}_i^{\mathrm T},\mathbf{Y}_i^{\mathrm T})^{\mathrm T}$ | 完全数据向量 |
| $U_\theta(\cdot)$ | 得分函数（分析模型） |
| $\Psi(\cdot)$ | 给定观测数据时缺失数据的模型，即**填补模型** |
| $\mathbf{Z}$ | 我们想估计其系数的协变量（关心） |
| $\mathbf{F}$ | 用来解释缺失的协变量（不关心，但有用） |
| $m^*(\mathbf{F},\mathbf{Z})$ | 填补模型给出的拟合值 |
| $\mu_i^{ipw}(S)$ | 在全集 $S=(1,\mathbf F,\mathbf Z)$ 上做 IPW 回归得到的拟合值 |

---

## 8.1 三个模型，两次机会

DR 方法同时用三个模型：

1. **填补模型**：用协变量 $\mathbf X$ 解释结局 $Y$；
2. **缺失模型**：给出每位受试者在每次访视被观测到的概率 $\pi_{ij}$；
3. **最终分析模型**：数据没有缺失时本来会用的那个模型，也就是回答科学问题的模型。

原书的承诺是：填补模型与缺失模型之中**有一个**写对（不是两个都写错），估计仍然无偏。这就是「双重稳健」的字面意思——对两种误设各有一重保险。

但这句话有三个容易被忽略的限定，先摆在前面：

- **最终分析模型仍然必须写对。** 这不是「三次机会」，是「两次机会 + 一个前提」。DR 保护的是缺失模型与填补模型，不保护你关心疗效的那个模型。
- **「无偏」在渐近意义上成立。** 有限样本里 DR 有偏倚，而且当两个模型都只是「差不多对」时，偏倚可能比你想的大。
- **它假定 MAR。** 缺失机制是 MNAR 时，DR 的推导从第一步就不成立。第 7 章那一整套敏感性分析，DR 替代不了。

原书 8.1 节还交代了本章为什么只讲 Vansteelandt et al. (2010) 这一种实现：因为它可以用 `PROC LOGISTIC`、`PROC MIXED`、`PROC GLIMMIX` 这些标准过程写出来，算得透明，需要独立 QC 复核时能复现。书里同时提到还有别的路子——Teshome et al. (2011) 把 MI 与 GEE 结合、Daniel and Kenward (2012) 的 MI 版 DR、Tchetgen (2009) 的似然版——但都只点名，不展开。

**教学补充**：这一段其实是在讲一个工程上的取舍。DR 的文献里有几十种估计量，它们在渐近意义下往往等价，差别在有限样本表现与实现难度。书选 Vansteelandt 是因为它「能用标准过程写出来」，而不是因为它理论上最优。你在实际项目里选哪一种，第一考虑应该是**能不能被独立复核**。

---

## 8.2 逆概率加权

### 8.2.1 表 8.1 的九个人

原书用 Carpenter and Kenward (2006) 的一个小例子开场。九个受试者，协变量 $x$ 有三个水平 A、B、C，结局 $y$ 在每个水平内是常数（1、2、3），观测指示 $r$ 与 $\pi$ 如下：

| $x_i$ | A | A | A | B | B | B | C | C | C |
|---|---|---|---|---|---|---|---|---|---|
| $y_i$ | 1 | 1 | 1 | 2 | 2 | 2 | 3 | 3 | 3 |
| $r_i$ | 1 | 0 | 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| $\pi_i$ | 1/3 | | | 1 | 1 | 1 | 2/3 | 2/3 | |
| $r_i/\pi_i$ | 3 | 0 | 0 | 1 | 1 | 1 | 1.5 | 1.5 | 0 |

$\pi_i$ 是「这个协变量水平下被观测到的比例」：A 组 3 人里观测到 1 人，$\pi=1/3$；B 组 3 人全观测到，$\pi=1$；C 组 3 人里观测到 2 人，$\pi=2/3$。

**全数据均值**是 $(1+1+1+2+2+2+3+3+3)/9=2$。这是我们在真实数据里**看不到**的那个数——那两个人缺失了。

**完整病例均值**是 $(1+2+2+2+3+3)/6=13/6\approx2.167$。偏高的原因很直白：A 组（结局最低）只有 1 个人代表，C 组（结局最高）有 2 个人代表，观测样本里高结局被过度代表了。

**IPW 的做法**是给每个观测到的人记 $1/\pi_i$ 的权重：

$$
\hat\mu_{\text{ipw}}=\frac{\sum_{i=1}^N (r_i/\hat\pi_i)\,y_i}{\sum_{i=1}^N r_i/\hat\pi_i}
=\frac{3+2+2+2+4.5+4.5}{3+1+1+1+1.5+1.5}=\frac{18}{9}=2 .
$$

权重和恰好是 9，等于原来的样本量——这不是巧合。$\sum_i r_i/\pi_i$ 的期望是 $\sum_i E[r_i]/\pi_i=\sum_i \pi_i/\pi_i=N$。**IPW 造出的「伪人群」总人数与原样本相同，只是每个人的份量变了。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 8.1　IPW 造出的「伪人群」</p>
    <p class="viz-sub">表 8.1 的九个受试者。点面积正比于权重。切换权重，看点估计怎么从 2.167 走回 2.000。<b>原书表 8.1</b>，逐格转录。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p81-mode">权重</label>
        <select id="p81-mode">
          <option value="cc">完整病例：观测到就记 1</option>
          <option value="ipw">IPW：记 1/π</option>
        </select>
      </div>
    </div>
    <div id="fig-ipw"></div>
    <div class="viz-readout prose" id="read-ipw"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测到（面积 ∝ 权重）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>未观测（权重 0）</span>
      <span class="item"><span class="swatch" style="background:var(--warm)"></span>当前权重下的均值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ipw");
    var sel = document.getElementById("p81-mode");
    var read = document.getElementById("read-ipw");
    if (!host || !sel || !window.MD) return;

    // 原书表 8.1，逐格转录
    var SUBJ = [
      { x: 1, y: 1, r: 1, lv: "A" }, { x: 2, y: 1, r: 0, lv: "A" },
      { x: 3, y: 1, r: 0, lv: "A" }, { x: 4, y: 2, r: 1, lv: "B" },
      { x: 5, y: 2, r: 1, lv: "B" }, { x: 6, y: 2, r: 1, lv: "B" },
      { x: 7, y: 3, r: 1, lv: "C" }, { x: 8, y: 3, r: 1, lv: "C" },
      { x: 9, y: 3, r: 0, lv: "C" }
    ];
    var PI = { A: 1 / 3, B: 1, C: 2 / 3 };

    function draw() {
      var mode = sel.value;
      var c = new window.MD.Chart(host, {
        height: 300, xDomain: [0.3, 9.7], yDomain: [0, 3.8],
        xLabel: "受试者", yLabel: "结局 y",
        xTickValues: [1, 2, 3, 4, 5, 6, 7, 8, 9],
        yTickValues: [0, 1, 2, 3],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([0.3, 9.7], [0, 3.8]);
      c.axes();

      var num = 0, den = 0;
      SUBJ.forEach(function (s) {
        var w = mode === "cc" ? s.r : s.r / PI[s.lv];
        num += w * s.y;
        den += w;
        if (s.r === 1) {
          c.dots([[s.x, s.y]], { color: "var(--series-1)", r: 2.4 + 3.2 * Math.sqrt(w) });
        } else {
          c.dots([[s.x, s.y]], { color: "var(--ink-3)", r: 2.4, ring: false });
        }
      });

      var m = num / den;
      c.hline(m, { color: "var(--warm)", dash: "6 4" });
      c.label(9.6, m, "均值 " + m.toFixed(3), { anchor: "end", dy: -8, color: "var(--warm)" });

      ["A", "B", "C"].forEach(function (lv, k) {
        c.label(2 + 3 * k, 3.55, lv + " 组（π = " + PI[lv].toFixed(2) + "）",
                { anchor: "middle", color: "var(--ink-3)" });
      });

      var msg;
      if (mode === "cc") {
        msg = "<p>完整病例：六个人各记 1 分，A 组只派出一个人、C 组派出两个人。" +
              "加权和 $1+2+2+2+3+3=13$，除以 6 得 <b>2.167</b>。</p>" +
              "<p>比全数据的 2 高 0.167。方向与数据一致：结局最低的 A 组在观测样本里" +
              "只剩一个代表，结局最高的 C 组却有两个——高结局被过度代表，均值就往上飘。</p>";
      } else {
        msg = "<p>IPW：A 组那一个人记 $1/(1/3)=3$，B 组三人各记 1，C 组两人各记 $1/(2/3)=1.5$。" +
              "加权和 $3+2+2+2+4.5+4.5=18$，权重和 $3+1+1+1+1.5+1.5=9$，比值 <b>2.000</b>。</p>" +
              "<p>权重和恰好等于 9，说明伪人群的总人数与原样本一致——IPW 不改变人数，" +
              "只改变每个人代表多少人。A 组那位现在代表 3 个人，C 组两位各代表 1.5 个人。</p>";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false }
        ] });
      }
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

`code/chapter-08.R` 第 1 节的实际输出：

```
全数据均值（9 人）： 2
完整病例均值（6 人）：2.166667 = 13/6
IPW（Horvitz–Thompson，除以 N=9）： 2
IPW（Hájek，除以 Σw）： 2
权重和 Σw = 9 （恰好 = 9，所以两种写法同值）
权重： 3.00  0.00  0.00  1.00  1.00  1.00  1.50  1.50  0.00
```

这里两种写法同值，是因为 $\sum w=9=N$。一般情况下 $\sum w$ 是随机的，两个估计量

$$
\hat\mu_{\text{HT}}=\frac1N\sum_i\frac{r_i}{\hat\pi_i}y_i,
\qquad
\hat\mu_{\text{H\"ajek}}=\frac{\sum_i (r_i/\hat\pi_i)y_i}{\sum_i r_i/\hat\pi_i}
$$

略有差别。Hájek 形式在有限样本里更稳（它自动把权重标准化到样本量），临床试验里一般用它。书上的式 (8.1) 是 Hájek 形式。

### 8.2.2 从均值到估计方程

多数试验要的不是一个总体均值，而是一组模型参数。把上面的逻辑推广到估计方程，就是原书的式 (8.2)：

$$
\sum_{i=1}^N \frac{r_i}{\hat\pi_i}\,U_\theta\!\left(\mathbf W_i,\boldsymbol\theta^{ipw}\right)=0,
\qquad \mathbf W_i=(\mathbf X_i^{\mathrm T},\mathbf Y_i^{\mathrm T})^{\mathrm T}.
$$

$U_\theta$ 是**全数据**的得分函数，不是观测数据的得分函数——只因为乘了 $r_i$，缺失的那些行自动消掉了。高斯情形下（式 8.3）：

$$
\sum_{i=1}^N \frac{r_i}{\hat\pi_i}\,\mathbf X_i\left(y_i-\mathbf X_i^{\mathrm T}\boldsymbol\beta\right)=0 .
$$

这就是**加权最小二乘**的正规方程。所以「IPW 回归」不需要特殊软件，一个带权重的 `lm` 或 `PROC GENMOD` 就够了。

相合性只依赖一件事：$\hat\pi_i$ 相合，也就是**缺失模型写对**。分析模型写对是前提（否则你估的不是那个 $\beta$），但 IPW 本身不保护它。

纵向数据里，$\pi_{ij}$ 按访视分别估：对每次访视 $j$ 单独跑一个 logistic，反应变量是 $R_{ij}$，只用第 $j-1$ 次访视仍被观测到的人。然后

$$
\pi_{ij}=\prod_{a=1}^{j}\hat\pi_{ia}
$$

是「到第 $j$ 次访视为止一次都没退出」的无条件概率。权重是它的倒数。

这个连乘是整章的枢纽，值得停一下。第 $j$ 次访视的 logistic 给的是**条件**概率：在前 $j-1$ 次都被观测到的条件下，第 $j$ 次也被观测到的概率。而 IPW 要的是**无条件**概率——因为一个人在第 $j$ 次访视仍然在数据里，意味着前 $j$ 次都没有退出。两者差一个连乘。`code/chapter-08.R` 第 4 节在模拟数据上验证了这一点：

```
各访视仍观测到的例数： 589 514 449 384 326
条件概率 π̂_ij 的均值（仅风险集）： 0.920  0.873  0.874  0.855  0.849
连乘后 π_ij 的均值（全体受试者）：       0.920  0.806  0.711  0.617  0.538
经验观测率：           0.920  0.803  0.702  0.600  0.509
```

连乘后的三列（0.806 / 0.711 / 0.617）与经验观测率（0.803 / 0.702 / 0.600）几乎逐位对上；条件概率那一行则一直停在 0.85–0.92，明显不是「还在数据里的概率」。把条件概率当权重用，第 5 次访视的组间差会从 27.99 变成 28.34——偏了 0.35。

### 8.2.3 IPW 的三条罪状

原书列了三条，第三条最容易被忘掉：

1. **缺失模型必须写对。** 写错，权重就错，观测值代表不了缺失值。实践中你无法知道这个模型对不对。
2. **概率很低的观测会拿到极大的权重。** 一条权重 50 的观测可以主导整个分析。而且这件事有点反直觉：**模型对「最能代表缺失者」的那批人预测得越准，IPW 的解就越不稳**——因为那批人在样本里本来就少，少样本推断本来就难。
3. **分析模型也必须写对。** 和所有缺失数据方法一样。

关于极端权重，Kang and Schafer (2007) 给的建议原书照抄了，值得原样记住：**可以截断大权重，不要删除拿到极端权重的受试者**。理由很干净——拿到最大权重的人，恰恰是最像缺失者的人，也就是你最想纳入模型的人。删掉他们，模型就有偏了。

`code/chapter-08.R` 第 4 节试了不同的截断点：

```
权重截断的代价（visit 5 的组间差，真值 26）：
  截断于 不截断：  27.99
  截断于     20：  27.99
  截断于     10：  27.99
  截断于      5：  28.47
  截断于      3：  28.46
```

这份模拟数据的最大权重是 7.89，所以截断在 10 以上等于没截。压到 5 以下，估计值开始向「不加权」的方向移动（可用病例的 27.37）。**截断不是免费的**：它用一点偏倚换一点方差，代价要在 SAP 里预先说清楚。

还有一条书里点了一句但没展开的：**估计得贴近 0 或 1 的概率，可能反映的不是概率机制**。如果方案规定「受试者一旦达到某条标准就必须退出」，那么退出是确定性的，不是随机的——此时 IPW 的逻辑根本不适用，因为「被观测到的概率」这个概念本身就不成立。这一点在精神科试验里很常见（比如躁狂评分超过某个阈值就必须停药）。

**教学补充：有效样本量。** 权重的不均匀程度有一个直接指标：

$$
\text{ESS}=\frac{\left(\sum_i w_i\right)^2}{\sum_i w_i^2}.
$$

$w_i$ 全相等时 ESS 等于观测人数；权重越不均，ESS 越小。第 4 节的模拟里，2262 个观测行的 ESS 是 2053，损失 9.3%——这份数据的权重还算温和。实践里如果 ESS 掉到观测人数的一半以下，就该去看缺失模型是不是放了太多变量、或者某些层的观测实在太少。ESS 比「最大权重」更能反映整体，建议两个都报。

---

## 8.3 双重稳健

### 8.3.1 式 (8.4)：两项各是什么

DR 估计方程是

$$
\sum_{i=1}^n\left[
\underbrace{\frac{r_i}{\hat\pi_i}\,U_\theta\!\left(\mathbf W_i,\boldsymbol\theta^{DR}\right)}_{\text{第一项}}
-\underbrace{\left(\frac{r_i}{\hat\pi_i}-1\right)\Psi\!\left(r_i,\mathbf W^{obs},\boldsymbol\theta^{DR}\right)}_{\text{第二项}}
\right]=0 . \tag{8.4}
$$

**第一项**就是上一节的 IPW：对观测到的应答做逆加权，$U_\theta$ 是最终分析模型。

**第二项**是增广。$\Psi(\cdot)$ 是给定观测数据时缺失数据的模型——也就是填补模型；文献里也叫 POD（probability of data）模型或倾向模型。注意括号里是 $\left(\frac{r_i}{\hat\pi_i}-1\right)$，不是 $\frac{r_i}{\hat\pi_i}$：对观测到的人，它是 $1/\hat\pi_i-1$；对缺失的人，它是 $-1$。

这一项的作用可以从两个方向看：

- 对**观测到**的人，它减去「填补模型本来就会预测到的部分」——观测值超出预测的部分才需要额外加权；
- 对**缺失**的人，它加上「填补模型预测的值」——$r_i=0$，第一项为 0，但第二项是 $-\left(0-1\right)\Psi=+\Psi$，把填补值贡献进来。

所以「$N$ 条观测中的每一条都非平凡地贡献于式 (8.4)」：缺失者对第一项贡献 0，对增广部分贡献非零；非缺失者对两项都有贡献。

**为什么它不破坏相合性？** 因为 $\Psi$ 那一项的期望是零，前提是缺失模型写对。这就是下一小节的推导。

### 8.3.2 线性回归下的推导

式 (8.4) 在线性回归下写成式 (8.5)：

$$
\sum_{i=1}^N\left[
\frac{r_i}{\hat\pi_i}\mathbf X_i\left(y_i-\mathbf X_i^{\mathrm T}\boldsymbol\beta\right)
-\left(\frac{r_i}{\hat\pi_i}-1\right)\hat E\left\{\mathbf X_i\left(y_i-\mathbf X_i^{\mathrm T}\boldsymbol\beta\right)\middle|\mathbf X\right\}
\right]=0 . \tag{8.5}
$$

设缺失模型正确。第二项的期望：

$$
E\left[\left(\frac{r_i}{\hat\pi_i}-1\right)\hat E\left(\mathbf X_i\{y_i-\mathbf X_i^{\mathrm T}\boldsymbol\beta\}\right)\right]
=E\left[\left(\frac{r_i}{\hat\pi_i}-1\middle|\mathbf X_i\right)\right]E\left[\hat E\left(\mathbf X_i(y_i-\mathbf X_i^{\mathrm T}\boldsymbol\beta)\right)\right].
$$

**这一步用上了 MAR**：正因为缺失只依赖已观测的 $\mathbf X$，才能把 $r_i$ 的条件期望从「给定 $y_i,\mathbf X_i$」降到「给定 $\mathbf X_i$」。原书在这里写的是「we can separate the first expectation and drop its conditioning on $y$ because of MAR」——这是整段推导唯一用到 MAR 的地方。

然后由弱大数定律 $\hat\pi_i\xrightarrow{P}\pi_i$，

$$
E\left(\frac{r_i}{\pi_i}-1\middle|\mathbf X_i\right)
=\frac{\Pr(r_i=1\mid\mathbf X_i)-\pi_i}{\pi_i}
=\frac{\pi_i-\pi_i}{\pi_i}=0 .
$$

第二项期望为零，剩下的只有第一项，也就是 IPW。**所以缺失模型对时，无论填补模型写什么，估计都相合。**

反过来，把式 (8.5) 的第二项乘开，可以整理成式 (8.6)：

$$
\sum_{i=1}^N\left[
\frac{r_i}{\hat\pi_i(\mathbf X)}\mathbf X_i\left(y_i-\hat E\{y_i\mid\mathbf X\}\right)
+\mathbf X_i\left\{\hat E\{y_i\mid\mathbf X\}-\mathbf X_i^{\mathrm T}\boldsymbol\beta\right\}
\right]=0 . \tag{8.6}
$$

现在假设填补模型 $\hat E\{y_i\mid\mathbf X\}$ 正确。第一项括号里是「观测值减预测值」，也就是一个线性回归的残差，期望为零，只剩第二项：

$$
\sum_{i=1}^N \mathbf X_i\left\{\hat E\{y_i\mid\mathbf X\}-\mathbf X_i^{\mathrm T}\boldsymbol\beta\right\}=0 .
$$

这就是「把预测值当真数据、做一次普通最小二乘」。填补模型对，预测值就相合，解出的 $\boldsymbol\beta$ 也相合——**与缺失模型无关**。

两个方向合起来：**缺失模型与填补模型，只要有一个对，DR 就相合。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 8.2　四个格子里，只有一格塌到完整病例上</p>
    <p class="viz-sub">400 次重复、每次 600 人。每一行是一条抽样分布（按该格的平均值与标准差画的正态近似），竖线是真值 0.8。<b>教学构造</b>：数字由 <code>code/chapter-08.R</code> 第 2 节算出。</p>
  </div>
  <div class="viz-body">
    <div id="fig-dr-grid"></div>
    <div class="viz-readout prose" id="read-dr-grid"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>完整病例</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>IPW</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>DR</span>
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>两个模型都错</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-dr-grid");
    var read = document.getElementById("read-dr-grid");
    if (!host || !window.MD) return;

    // code/chapter-08.R 第 2 节的实际输出
    var ROWS = [
      { lab: "完整病例（CC）",       mean: 0.7623, sd: 0.1724, color: "var(--ink-3)" },
      { lab: "IPW（π 对）",           mean: 0.8002, sd: 0.1989, color: "var(--series-4)" },
      { lab: "DR（填补对、π 错）",    mean: 0.7938, sd: 0.1514, color: "var(--series-1)" },
      { lab: "DR（填补错、π 对）",    mean: 0.8002, sd: 0.1989, color: "var(--series-1)" },
      { lab: "DR（两个都对）",        mean: 0.7919, sd: 0.1533, color: "var(--series-1)" },
      { lab: "DR（两个都错）",        mean: 0.7623, sd: 0.1724, color: "var(--danger)" }
    ];
    var TRUTH = 0.8;

    var c = new window.MD.Chart(host, {
      height: 340, margin: { top: 26, right: 178, bottom: 44, left: 158 },
      xDomain: [0.55, 1.05], yDomain: [0, ROWS.length + 1.2],
      xLabel: "治疗效应估计", yLabel: "",
      xTicks: 5, yTicks: 0, yFormat: function () { return ""; },
      xFormat: function (v) { return v.toFixed(2); }
    });
    c.setScales([0.55, 1.05], [0, ROWS.length + 1.2]);
    c.axes();

    c.vline(TRUTH, { color: "var(--ink-3)", dash: "5 4" });
    c.label(TRUTH, ROWS.length + 0.95, "真值 0.80", { anchor: "middle", dy: 4, color: "var(--ink-3)" });

    var xs = [];
    for (var k = 0; k <= 120; k++) xs.push(0.55 + (0.5 * k) / 120);

    ROWS.forEach(function (row, idx) {
      var base = ROWS.length - idx - 0.35;
      var h = 0.82;
      var up = xs.map(function (x) {
        var z = (x - row.mean) / row.sd;
        return [x, base + h * Math.exp(-0.5 * z * z)];
      });
      c.area(up, { color: row.color, opacity: 0.16, baseline: base });
      c.line(up, { color: row.color, width: 1.8 });
      c.dots([[row.mean, base]], { color: row.color, r: 3.4 });
      c.label(0.55, base + 0.12, row.lab, { anchor: "start", dx: -150, color: "var(--ink)" });
      c.label(1.05, base + 0.06,
              "偏倚 " + (row.mean - TRUTH >= 0 ? "+" : "") + (row.mean - TRUTH).toFixed(3) +
              "，SD " + row.sd.toFixed(3),
              { anchor: "start", dx: 10, color: "var(--ink-3)" });
    });

    read.innerHTML =
      "<p>六行的真值都是 0.80。看两件事：<b>峰在哪儿</b>（偏倚）与<b>峰有多宽</b>（标准差）。</p>" +
      "<p>第一行完整病例的峰在 0.762，偏左 0.038——它是有偏的。最后一行「两个都错」的峰" +
      "与第一行完全重合：两个模型都写错时，DR 退化成完整病例分析，一点保护都没有。</p>" +
      "<p>中间三行的峰都贴着 0.80。注意「填补错、π 对」那一行与 IPW 那一行完全一样——" +
      "这不是巧合：缺失模型对时，增广项的期望为零，它只增加噪声，不改变位置。</p>" +
      "<p>再看宽度：IPW 的 SD 是 0.199，DR（两个都对）是 0.153，窄了 23%。" +
      "这就是 DR 除了稳健之外的第二个好处——它把部分观测者的信息也用上了。</p>";
    if (window.renderMathInElement) {
      window.renderMathInElement(read, { delimiters: [
        { left: "$$", right: "$$", display: true },
        { left: "$", right: "$", display: false }
      ] });
    }
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

`code/chapter-08.R` 第 2 节的完整输出：

```
方法               平均   偏倚      SD    RMSE
CC                   0.7623  -0.0377  0.1724  0.1762
IPW_pi对            0.8002   0.0002  0.1989  0.1986
IPW_pi错            0.7623  -0.0377  0.1724  0.1762
DR_填对pi错       0.7938  -0.0062  0.1514  0.1513
DR_填错pi对       0.8002   0.0002  0.1989  0.1986
DR_都对            0.7919  -0.0081  0.1533  0.1533
DR_都错            0.7623  -0.0377  0.1724  0.1762
DR_填对pi常数    0.7938  -0.0062  0.1514  0.1513
真值 = 0.8
```

三件事值得细看：

**第一，「DR 填对 π 错」那一行有 −0.006 的残余偏倚，不是零。** 有限样本里 DR 有偏倚，而且这份模拟里它的标准误是 $0.1514/\sqrt{400}=0.0076$，所以 −0.0062 不到一个标准误——是噪声，不是系统性偏倚。同一行里「DR 两个都对」是 −0.0081，也在同一个量级。**不要把「相合」读成「有限样本无偏」。**

**第二，「IPW π 错」与「CC」逐位相同。** 因为这份模拟里「错的缺失模型」只放了 `trt`，而 `trt` 只有两个水平，所以 π̂ 在组内是常数（0.61 与 0.60）。权重在组内为常数、分析模型又含 `trt` 时，加权最小二乘退化成普通最小二乘。**「缺失模型只放分析模型里已有的变量」时，IPW 就是完整病例分析**——这句话值得单独记下来，因为它是实践中最常见的「以为做了 IPW，其实什么都没做」。

**第三，「DR 填对 π 常数」与「DR 填对 π 错」相同。** 同样的原因：π 模型是常数还是分组常数，对增广项的影响一样。这提醒你，**DR 的保护来自「填补模型」，不是来自「有一个 π 模型」**。π 模型写成一个常数，DR 仍然能靠填补模型活下来。

### 8.3.3 优点与局限

原书的清单：

**优点**

- 缺失模型与填补模型有一个对，就相合。比 IPW、MMRM 或单用填补对误设的防护更强。

**局限**

- 最终分析模型必须对。
- 假定 MAR。
- 因为内含 IPW，8.2 节的三条局限全部继承：低概率观测拿大权重、可能主导分析。

**教学补充：三点书里没写、但审稿时会被问到的。**

1. **「两次机会」不等于「两次独立的机会」。** 两个模型通常用同一批协变量、在同一批数据上估。如果数据本身对某个方向的信息很弱（比如某层只有个位数的观测），两个模型可能朝同一个方向错。DR 的推导假定「至少一个模型正确」，而不是「两个错误互相抵消」。
2. **两个模型都中等程度地错时，DR 可能不如 IPW。** 这是 Kang and Schafer (2007) 那篇论文的核心警告：他们的模拟里，倾向模型严重误设时，DR 的偏倚与方差都可以很大。DR 是「有一个对就行」，不是「错一点也没关系」。
3. **增广项会带来额外的方差。** 演示 8.2 里「填补错、π 对」那一行与 IPW 完全同值但 SD 也相同——因为在这份模拟里增广项恰好是零。一般情况下增广项不为零，它带来方差；只有当填补模型提供了真实信息时，这笔方差才划得来。

---

## 8.4 Vansteelandt 方法

### 8.4.1 Z 与 F 的分工

Vansteelandt et al. (2010) 把所有协变量 $\mathbf X$ 分成两组：

- $\mathbf Z$：我们想估计其系数的协变量（比如治疗效应）；
- $\mathbf F$：用来解释结局与缺失之间关系的协变量。我们不关心 $\mathbf F$ 与 $Y$ 的关系。

分工规则：

| 变量类型 | 放哪儿 | 进哪些模型 |
|---|---|---|
| 只关心、不预测缺失 | $\mathbf Z$ | 缺失模型、填补模型、最终模型 |
| 关心、也预测缺失 | $\mathbf Z$ | 三个模型都用（**不要**放 $\mathbf F$） |
| 不关心、但预测缺失 | $\mathbf F$ | 缺失模型、填补模型；**不进**最终模型 |

第二行是最容易做错的：一个变量如果既是你关心的、又能预测缺失，它必须进 $\mathbf Z$。因为最终分析模型要对它估系数，而它同时又是缺失模型的一部分——两边的信息必须一致。

**教学补充：这和 MI 里的「填补模型可以比分析模型宽」是同一件事，但强制性不同。** 第 6 讲说过，MI 的填补模型应当包含分析模型的所有变量，还可以额外加辅助变量；漏掉会引入偏倚，但模型仍然能跑。Vansteelandt 方法把这件事写进了估计量本身：$\mathbf F$ 只能进填补模型，$\mathbf Z$ 必须进最终模型，越界就直接改变估计量的性质。这是「设计上的约束」而不是「建议」。

### 8.4.2 四步

原书 8.4 节给出的程序：

1. 拟合一个 logistic 回归，把被观测的概率表示成 $\mathbf F$ 与 $\mathbf Z$ 的函数，得到每位受试者的 $\hat\pi_i$。
2. 在 $y_i$ 被观测到的数据上，用全部协变量 $\mathbf F$ 与 $\mathbf Z$ 对 $y_i$ 拟合一个 GLM，**权重取 $\hat\pi_i^{-1}$**。用 $m^*(\mathbf F,\mathbf Z)$ 表示对**全体受试者**（含缺失者）的拟合值。
3. 用 $m^*(\mathbf F,\mathbf Z)$ 替换 $y_i$，对全体受试者再拟合一个 GLM，**只纳入 $\mathbf Z$**，不加权。
4. 只要第 3 步的模型对，并且第 1 步与第 2 步的模型至少有一个对，系数估计就相合。

第 2 步加权、第 3 步不加权，是这套方法最容易被记反的地方。理由是：第 2 步要估的是**总体**的 $E[y\mid \mathbf F,\mathbf Z]$，样本里高结局的人被过度代表，所以要加权还原；第 3 步的「数据」已经是模型给出的拟合值，每个人一条，没有代表性问题，所以不加权。

### 8.4.3 为什么第一项恒为零

这是全书最漂亮的一段代数。式 (8.7) 是式 (8.6) 在 $\mathbf Z$/$\mathbf F$ 拆分下的重写：

$$
\sum_{i=1}^n\left[
\frac{r_i}{\hat\pi_i(\mathbf F,\mathbf Z)}\mathbf Z_i\left(y_i-\hat E\{y_i\mid\mathbf F,\mathbf Z\}\right)
+\mathbf Z_i\left\{\hat E\{y_i\mid\mathbf F,\mathbf Z\}-\mathbf Z_i^{\mathrm T}\boldsymbol\beta\right\}
\right]=0 . \tag{8.7}
$$

Vansteelandt 方法取的是一个特例：**用 IPW 估计量本身去算 $\hat E\{y_i\mid\mathbf F,\mathbf Z\}$**。设 $S=(1,\mathbf F,\mathbf Z)$ 是加了截距的完整协变量空间，式 (8.8) 是

$$
\sum_{i=1}^N\left[
\frac{r_i}{\hat\pi_i(S)}S_i\left(y_i-\mu_i^{ipw}(S)\right)
\right]+\sum_{i=1}^N\left[\mathbf Z_i\left\{\mu_i^{ipw}(S)-\mathbf Z_i^{\mathrm T}\boldsymbol\beta\right\}\right]=0 . \tag{8.8}
$$

**第一项恒为零**，因为 $\mu^{ipw}(S)$ 就是「用 $S$ 做加权回归」的解，而第一项正是那个加权回归的正规方程在解处取值——正规方程在解处当然为零。于是式 (8.8) 塌成式 (8.9)：

$$
\sum_{i=1}^N \mathbf Z_i\left\{\mu_i^{ipw}(S)-\mathbf Z_i^{\mathrm T}\boldsymbol\beta\right\}=0 . \tag{8.9}
$$

用一句话概括：

> **DR = 先在全部协变量上做一次 IPW 回归，再把拟合值投影到关心的协变量 $\mathbf Z$ 上。**

`code/chapter-08.R` 第 3 节在数据上验证了这个恒等式：

```
式 (8.8) 第一项的四个分量（应为 0）：
[1]  8.035e-13 -2.989e-13 -1.051e-13  4.979e-13
最大绝对值： 8.034684e-13
式 (8.9) 的解（trt 系数）： 0.8636444
AIPW 估计方程的解：        0.8636444
两者之差：                -2.109424e-15
```

量级 1e-13，是浮点误差。

**如果第 2 步不加权会怎样？** 第一项就不再为零：

```
若填补模型改用不加权 OLS，第一项变成：
[1]  -4.079 -11.870  -7.140  -2.887
```

四个分量全部远离零。这就是书上为什么坚持第 2 步要用 IPW 估计量：**只有它能让第一项恰好消失，从而把问题化简成「一次加权回归 + 一次投影」**。换成普通 OLS 拟合，式 (8.8) 的两项不再互相抵消，整个化简就没了。

这个恒等式还有一个实践上的推论，值得记下来：**当填补模型的设计阵恰好等于最终模型的设计阵时，DR 与 IPW 完全同值**。因为此时 $S=\mathbf Z$，投影是恒等变换。`code/chapter-08.R` 第 4 节在纵向数据上验证了这一点：

```
visit 5 的组间差（真值 26）：
  可用病例（不做任何加权）：         27.37
  IPW：                             27.56
  DR（填补模型 = 最终模型）：        27.56
  DR（填补模型含辅助变量 base_tst）： 27.99
  完全数据下的 LS 均值差：           26 （数据生成时设定）
```

所以 DR 的「额外好处」全部来自**填补模型比最终模型多出来的那部分协变量**。如果两者一样，DR 只是 IPW 的一个更贵的写法。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 8.3　辅助变量越强，DR 越划算</p>
    <p class="viz-sub">横轴是基线 TST 对结局的系数（填补模型里放了它，最终模型里没放）。纵轴是 200 次自助抽样的标准差。<b>教学构造</b>：数字由 <code>code/chapter-08.R</code> 第 4 节的扫描算出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p83-aux">辅助变量强度 <output id="p83-out">0.35</output></label>
        <input type="range" id="p83-aux" min="0" max="5" step="1" value="3">
      </div>
    </div>
    <div id="fig-aux"></div>
    <div class="viz-readout prose" id="read-aux"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>IPW</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>DR（填补模型含辅助变量）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-aux");
    var sl = document.getElementById("p83-aux");
    var out = document.getElementById("p83-out");
    var read = document.getElementById("read-aux");
    if (!host || !sl || !window.MD) return;

    // code/chapter-08.R 第 4 节「辅助变量强度扫描」的实际输出
    var AUX = [0, 0.10, 0.20, 0.35, 0.50, 0.70];
    var IPW = { est: [27.31, 27.41, 26.66, 27.56, 30.62, 26.69],
                sd:  [3.22, 3.23, 3.50, 4.25, 5.44, 6.91] };
    var DR  = { est: [27.31, 27.68, 27.30, 27.99, 29.81, 30.02],
                sd:  [3.22, 3.28, 3.51, 3.90, 4.25, 5.16] };

    function draw() {
      var k = +sl.value;
      out.textContent = AUX[k].toFixed(2);

      var c = new window.MD.Chart(host, {
        height: 300, xDomain: [-0.02, 0.75], yDomain: [2.8, 7.4],
        xLabel: "辅助变量（base_tst）对结局的系数", yLabel: "组间差的标准差",
        xTicks: 4, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([-0.02, 0.75], [2.8, 7.4]);
      c.axes();

      var ip = AUX.map(function (a, i) { return [a, IPW.sd[i]]; });
      var dr = AUX.map(function (a, i) { return [a, DR.sd[i]]; });

      c.line(ip, { color: "var(--series-4)", width: 2 });
      c.line(dr, { color: "var(--series-1)", width: 2 });
      c.dots(ip, { color: "var(--series-4)", r: 3.6 });
      c.dots(dr, { color: "var(--series-1)", r: 3.6 });

      c.vline(AUX[k], { color: "var(--ink-3)", dash: "3 3" });
      c.dots([[AUX[k], IPW.sd[k]]], { color: "var(--series-4)", r: 6 });
      c.dots([[AUX[k], DR.sd[k]]], { color: "var(--series-1)", r: 6 });

      var ratio = DR.sd[k] / IPW.sd[k];
      var msg = "<p>当前 aux = <b>" + AUX[k].toFixed(2) + "</b>：" +
                "IPW 的 SD 是 " + IPW.sd[k].toFixed(2) +
                "，DR 的 SD 是 " + DR.sd[k].toFixed(2) +
                "，比值 <b>" + ratio.toFixed(3) + "</b>。</p>" +
                "<p>点估计：IPW " + IPW.est[k].toFixed(2) +
                "，DR " + DR.est[k].toFixed(2) + "（真值 26）。</p>";
      if (k === 0) {
        msg += "<p>aux = 0 时两线重合。此时辅助变量对结局毫无信息，填补模型与最终模型" +
               "在设计阵上只差一个常数为零的列，DR 退化成 IPW——它不会凭空造出效率。</p>";
      } else if (k <= 2) {
        msg += "<p>这一带的比值在 1 附近上下跳，甚至略大于 1。DR 的「更有效」是" +
               "渐近性质，单次模拟里会被抽样噪声盖住。<b>不要用一次模拟的 SD 去证明 DR 更好。</b></p>";
      } else {
        msg += "<p>辅助变量越强，IPW 的 SD 涨得越快：它只给观测到的人加权，" +
               "当结局里有一大块变异由辅助变量解释时，观测者的加权信息就不够了。" +
               "DR 用填补模型把未观测者的那部分信息接进来，SD 涨得慢。</p>";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false }
        ] });
      }
    }
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

完整扫描（`code/chapter-08.R` 第 4 节）：

```
辅助变量强度扫描（base_tst 的系数；B = 200）：
   aux        IPW       SD         DR       SD   DR/IPW
  0.00      27.31     3.22      27.31     3.22    0.999
  0.10      27.41     3.23      27.68     3.28    1.015
  0.20      26.66     3.50      27.30     3.51    1.002
  0.35      27.56     4.25      27.99     3.90    0.918
  0.50      30.62     5.44      29.81     4.25    0.781
  0.70      26.69     6.91      30.02     5.16    0.746
```

注意 aux = 0.10 与 0.20 两行的比值略大于 1。这不是「DR 更差」，是单次模拟的噪声——每一行的点估计本身也在 26.66 到 30.62 之间跳。**要论证 DR 的效率优势，看的是趋势，不是某一行。**

### 8.4.4 纵向扩展

原书 8.4.2.2 节把四步法搬到纵向数据上，做了五件事：

**一、逐访视 logistic，条件在前面的访视上。** 对每次访视 $j$ 单独跑 logistic，反应变量 $R_{ij}$，只用第 $j-1$ 次访视仍被观测到的人。默认的缺失模型包含基线协变量，再加上第 0 到 $j-1$ 次访视的基线后变量与反应变量。

**二、连乘。** $\pi_{ij}=\prod_{a=1}^{j}\hat\pi_{ia}$，权重取倒数。第 8.2.2 节已经算过这一步的必要性。

**三、完全观测的访视：$\pi=1$。** 如果某次访视所有人都被观测到，反应变量只有一个水平，`PROC LOGISTIC` 跑不了（它需要两组）。宏的处理是直接令 $\pi_{ij}=1$，从下一次访视开始拟合。附录 8.C 的失眠症代码就是这么做的：

```
*As the first visit was fully observed, give each subject a probability
of 1 make a dataset with probabilities 1 for each subject;
DATA p_1;
SET p_2 (KEEP=replicate subjid trt);
prob_1=1;
```

`code/chapter-08.R` 第 4 节构造了一份第 1 次访视无退出的数据验证这条：

```
构造一份第 1 次访视无退出的数据：
  第 1 次访视观测例数： 640 / 640
  π_i1 全部设为 1： TRUE
  若强行对第 1 次访视跑 logistic，R 全为 1，模型不可识别。
```

**四、不收敛时用 $\sqrt{\hat\pi_{ij}}$ 合并。** 如果某次访视的 logistic 因为准分离或完全分离不收敛，宏就跳到下一个能算的访视，把跨 $q$ 次访视的累积概率开 $q$ 次方，当作每次访视的概率。躁狂症数据的第 1 次访视就是这样处理的：

```
*PROC LOGISTIC for Visit 1 didn't converge so pooled probability is
sqrt(prob_2);
DATA p_2;
SET p_2;
prob_2=SQRT(prob_2);
RUN;
DATA overall_probability;
SET p_2;
prob_1=prob_2;
prob_2 = prob_1*prob_2;
RUN;
```

注意这两步合起来做了什么：`prob_2` 先开方，然后 `prob_1 = prob_2`、`prob_2 = prob_1 * prob_2`，于是 `prob_2` 又变回原来的累积概率，`prob_1` 是它的平方根。**开方只是为了把累积概率分摊到两次访视上；连乘回去就还原了。** 第 4 节的数值演示：

```
sqrt 合并的数值演示（第 1 次访视的模型不收敛时）：
  直接估计 P(第 1、2 次都观测) 的均值： 0.8078
  用第 2 次访视的累积概率：             0.8078
  开方当作每次访视的概率：              0.898
  两者相乘：                            0.8078 （回到累积概率）
```

这个操作是一个**近似**：它假定两次访视的退出风险相同。方案驱动的退出（比如「第 1 次访视后允许因不耐受退出」）会让这个假定不成立，此时合并出来的 $\pi_{i1}$ 就偏了。书里没讨论这一点。

**五、单调缺失是硬条件。** 原书 8.4.2.4 节第 1 条写得很直接：「本方法假定缺失情况是单调的；若试验数据为非单调缺失，则不能使用宏。」因为连乘 $\prod_{a\le j}\hat\pi_{ia}$ 只在「一旦缺失，其后全缺失」时等于「到第 $j$ 次仍在数据里」的概率。非单调缺失下，一个人可能第 2 次缺失、第 3 次又有值，连乘就不再是那个概率了。

**教学补充：** 这条限制比它看上去更严重。第 6 讲讨论过，真实试验里的非单调缺失往往来自「漏访后补访」或者「某个量表某次没填」。如果数据非单调，你可以先把它单调化（比如把补访的值丢掉、或者把中间缺失后的值全部置为缺失），但这本身就是一个分析决策，要在 SAP 里写明。**Vansteelandt 方法对缺失模式的这个要求，是它相比 MI 最大的劣势**——MI 只要在填补模型里按时间顺序排变量就能处理非单调。

### 8.4.5 方差：为什么必须自助法

原书 8.4.2.1 节的理由一句话：最终分析模型（第 3 步）的反应值是前一步加权 GLM（第 2 步）的预测值，**标准输出会低估真实方差**。

这句话的具体机制，`code/chapter-08.R` 第 4 节给了两个极端：

```
模型自带的 SE（把 m* 当真数据）：
  填补模型 = 最终模型： 3.97e-14 （残差 SD  5.02e-13 ）
  填补模型含 base_tst： 2.15 （残差 SD  27.3 ）
```

**第一种：填补模型的设计阵恰好等于最终模型的设计阵。** 此时 $m^*$ 落在最终模型的列空间里，残差是浮点误差，SE 直接塌到 $10^{-14}$。这不是「偏小」，是**根本不能用**。

**第二种：填补模型多一个辅助变量。** 残差正常（27.3），但 SE 仍然只有自助法的 53%。原因还是同一个：$m^*$ 是估出来的，它自身的抽样变异没有进入这个 SE。

所以方差必须用**非参数自助法**：

1. 从原始受试者集合中有放回抽一份样本，人数与原数据相同；
2. 在这份样本上**把四步法整个重做一遍**——包括重新估 $\pi$、重新拟合加权 GLM、重新做最终回归；
3. 重复 $B$ 次，用 $\hat{\boldsymbol\theta}^*(b)$ 的经验标准差当 SE。

第 2 点里的「包括重新估 $\pi$」很容易漏。如果只对最终回归做自助（固定 $\pi$ 与 $m^*$），得到的是「条件在填补模型上」的方差，仍然偏小。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 8.4　自助样本数取多少才够</p>
    <p class="viz-sub">实线是「前 B 个自助样本算出的 SE」。灰点是每 50 个样本一组的组内 SD——它们散得越开，说明 B 还不够。虚线是 B = 1000 时的最终值 4.062。<b>教学构造</b>：数据来自 <code>code/chapter-08.R</code> 第 5 节的 1000 次自助。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p84-b">自助样本数 B <output id="p84-out">100</output></label>
        <input type="range" id="p84-b" min="0" max="59" step="1" value="9">
      </div>
    </div>
    <div id="fig-boot"></div>
    <div class="viz-readout prose" id="read-boot"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>累计 SE</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>每 50 个样本的组内 SD</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-boot");
    var sl = document.getElementById("p84-b");
    var out = document.getElementById("p84-out");
    var read = document.getElementById("read-boot");
    if (!host || !sl || !window.MD) return;

    // code/chapter-08.R 第 5 节的实际输出
    var B = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150,
             160, 170, 180, 190, 200, 220, 240, 260, 280, 300, 320, 340, 360,
             380, 400, 420, 440, 460, 480, 500, 520, 540, 560, 580, 600, 620,
             640, 660, 680, 700, 720, 740, 760, 780, 800, 820, 840, 860, 880,
             900, 920, 940, 960, 980, 1000];
    var SE = [3.067, 4.202, 4.555, 4.225, 4.096, 4.143, 3.909, 3.947, 4.104,
              4.054, 3.987, 4.040, 4.067, 4.034, 4.087, 4.075, 3.990, 4.055,
              4.040, 4.027, 4.109, 4.098, 4.087, 4.032, 4.028, 4.053, 4.021,
              3.986, 4.003, 3.963, 3.974, 4.032, 4.043, 4.071, 4.088, 4.084,
              4.084, 4.079, 4.091, 4.100, 4.091, 4.070, 4.052, 4.061, 4.043,
              4.036, 4.063, 4.057, 4.066, 4.083, 4.107, 4.102, 4.084, 4.082,
              4.092, 4.116, 4.117, 4.098, 4.082, 4.062];
    var GRP = [4.096, 3.681, 4.100, 3.881, 4.390, 3.564, 4.059, 3.422, 4.578,
               4.549, 3.752, 4.350, 3.376, 3.948, 4.193, 4.311, 4.191, 4.123,
               4.448, 3.034];
    var FULL = 4.062;

    function draw() {
      var k = +sl.value;
      out.textContent = B[k];

      var c = new window.MD.Chart(host, {
        height: 320, xDomain: [0, 1050], yDomain: [2.9, 4.85],
        xLabel: "自助样本数 B", yLabel: "SE 的估计",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 1050], [2.9, 4.85]);
      c.axes();

      c.hline(FULL, { color: "var(--ink-3)", dash: "5 4" });

      var gpts = GRP.map(function (v, i) { return [25 + 50 * i, v]; });
      c.dots(gpts, { color: "var(--ink-3)", r: 3.2 });

      var line = B.slice(0, k + 1).map(function (b, i) { return [b, SE[i]]; });
      c.line(line, { color: "var(--series-1)", width: 2 });
      c.dots([[B[k], SE[k]]], { color: "var(--series-1)", r: 5.5 });

      var rel = SE[k] / FULL;
      var msg = "<p>B = <b>" + B[k] + "</b> 时，累计 SE 是 <b>" +
                SE[k].toFixed(3) + "</b>，是 B = 1000 那个值的 " +
                (100 * rel).toFixed(1) + "%。</p>";
      if (k < 5) {
        msg += "<p>B 只有几十时，SE 还在剧烈晃动：B = 10 时算出 3.067，B = 30 时算出 4.555。" +
               "自助法用的是「估计值的经验分布」，样本太少，这个分布本身就没估准。</p>";
      } else if (k < 20) {
        msg += "<p>到 B = 100–200，累计 SE 已经在 4.0 附近稳下来了。" +
               "这就是 Efron–Tibshirani 说的「多数例子 50–200 就够」。</p>";
      } else {
        msg += "<p>再加样本数，曲线基本是一条水平线——边际收益很小。B 超过几百之后，" +
               "真正的不确定性来自原始数据本身，不是自助的随机性。</p>";
      }
      msg += "<p>看灰点：每 50 个样本一组的组内 SD 在 3.03 到 4.58 之间跳。" +
             "这 20 个数的均值是 4.002、标准差 0.42，<b>变异系数 CV = 0.105</b>。" +
             "CV 就是「SE 的估计」本身的不确定性；CV 越小，说明 B 越够用。</p>";
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false }
        ] });
      }
    }
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

`code/chapter-08.R` 第 5 节的完整输出：

```
=== 5. 自助法标准误 ===
成功的自助样本： 1000 / 1000
自助法 SE： 4.062
模型自带 SE： 2.15 ，只有自助法的  53.0%

B 与 SE 估计的稳定性：
     B       SE 相对 B=1000
    25    4.443    1.094
    50    4.096    1.009
   100    4.054    0.998
   200    4.027    0.991
   500    4.088    1.006
  1000    4.062    1.000

Efron–Tibshirani 的变异系数法：把 1000 个估计切成 20 组，
  每组 50 个：SE 的均值 4.002 ，组间 SD 0.42 ，CV = 0.105
```

**教学补充：这是整群自助法（cluster bootstrap），不是普通自助法。** 原书说「从原始受试者集合中有放回抽出一份样本」——注意抽的单位是**受试者**，不是「受试者 × 访视」的行。纵向数据里同一个人五次访视的观测是相关的，如果按行重抽，一个人可能在第 1 次访视被抽中两次、第 3 次一次也没抽中，个体内部的依赖结构就被打散了，SE 会偏小。抽受试者、把这个人所有的访视一起带进来，才保住依赖结构。

原书没有强调这一点，但代码是对的（`PROC SURVEYSELECT DATA=maniah SAMPSIZE=1100` 抽的是 1100 个受试者）。**你自己实现时如果写成按行重抽，SE 会系统性偏小。**

### 8.4.6 最终分析模型

原书 8.4.2.3 节给了三条建议：

1. **只放获得目标估计所必需的协变量。** 通常是治疗、访视、治疗×访视。
2. **不要放基线后变量。** 如果某个基线后变量既与反应有关、又与治疗有关，把它放进去会低估治疗效应——因为它「吸收」了一部分治疗效应，而这部分效应本身可能就是治疗起作用的方式。
3. **不要放太多系数。** 过度设定会让方差膨胀。

**教学补充：第 2 条和第 7 章的「条件化在基线后变量上」是同一个陷阱。** 第 7 讲讨论过，如果把「退出后是否接受救援治疗」这类基线后变量放进分析模型，你估的就不再是「随机化分组的效果」，而是「随机化分组在给定救援治疗下的效果」——这是另一个估计目标。Vansteelandt 方法把 $\mathbf F$ 放在填补模型里、不放最终模型，正是为了避开这件事。

### 8.4.7 宏的七条特性

原书 8.4.2.4 节的清单：

| # | 特性 | 含义 |
|---|---|---|
| 1 | 非单调缺失 | **不能用**。必须单调。 |
| 2 | 回归参数怎么估 | 第 2 步用全部数据算预测值；统计师可指定最终模型放哪些协变量。 |
| 3 | 对回归参数的限制 | 可指定填补模型与最终模型的变量；可自定义各次访视的缺失模型；模型不收敛时可退回默认模型。 |
| 4 | 协变量中的缺失 | **任何协变量都不得含缺失值。** |
| 5 | 协变量类型 | 允许类别型与连续型。 |
| 6 | 结局类型 | 允许二分类与连续型；连续型自动用序贯线性回归填补，二分类用 logistic。 |
| 7 | 辅助变量 | 可以方便地加进缺失模型与填补模型。 |

第 4 条是这套方法最硬的限制。失眠症数据里的 SQS 与 MSS 都有缺失，所以不能当协变量用——原书 8.5.2 节直说了这一点，最终只能用基线 MSS 与治疗×访视。

**教学补充：这条限制的实际代价。** 如果一份数据里有很多带缺失的协变量，Vansteelandt 方法就处于劣势，原书也承认这一点（「不及 MI」）。MI 可以把不完整观测的受试者的基线后数据也用上；Vansteelandt 方法只能把它们丢掉，或者先做一次单一填补（但那会引入它自己的问题）。**所以「DR 还是 MI」这个选择，第一考虑不是统计性质，而是你的协变量干不干净。**

---

## 8.5 两个数据集

### 8.5.1 躁狂症（二分类结局）

躁狂症数据的反应变量是从 YMRS 导出的二分类应答。二分类结局的处理有一个额外步骤：最终分析模型要用**二项表示法**，把反应写成「成功数 / 试验次数」的形式：

```
DATA ymrs_boot_vert;
SET ymrs_boot_vert;
denom=1;
RUN;
PROC GLIMMIX DATA= ymrs_boot_vert;
CLASS trt visit;
MODEL resp/denom=trt visit trt*visit/DIST=binomial LINK=logit;
```

`resp` 是第 2 步算出的应答概率（一个 0 到 1 之间的连续数），`denom=1` 是每人每次访视一次试验。这样 `PROC GLIMMIX` 就把「概率」当成「一次 Bernoulli 试验的成功概率」来拟合——**这正是把拟合值当真数据所需的接口**。

原书表 8.2（印刷页 390）：

| TRT | LSMEANS（log odds） | SE | Odds | 组间差 | SE | OR | p |
|---|---|---|---|---|---|---|---|
| 1 | 0.5 | 0.1 | 1.7 | | | | |
| 2 | 0.7 | 0.1 | 2.1 | 0.2 | 0.1 | 1.2 | 0.1454 |

`code/chapter-08.R` 第 7 节核对了这张表：

```
-- 表 8.2：log-OR 与优势的换算 --
exp(0.5) = 1.6487 → 一位小数 1.6 ；书上印 1.7
exp(0.7) = 2.0138 → 一位小数 2.0 ；书上印 2.1
exp(0.2) = 1.2214 → 一位小数 1.2 ；书上印 1.2 ✓
一位小数下的可行解：LSMEANS 0.52 / 0.72，差 0.20，OR = 1.2
p = 0.1454 需要 |t| = 1.456 ，SE = 0.20 / 1.456 = 0.1374 → 一位小数 0.1 ✓
```

结论：表 8.2 在一位小数精度内**自洽**。取 LSMEANS 的真值为 0.52 与 0.72（都四舍五入到印刷的 0.5 与 0.7），则 $\exp(0.52)=1.68\to1.7$、$\exp(0.72)=2.05\to2.1$、差 0.20、$\exp(0.20)=1.22\to1.2$；$p=0.1454$ 反解出 $|t|=1.456$，$SE=0.20/1.456=0.137$，四舍五入到 0.1。整条链是通的。

但**读者直接拿印刷的 0.5 去算 $\exp$，会得到 1.6，不是 1.7**。这是舍入链的固有现象，不是错误——只是提醒你，表里的 OR 列不能由同表的 log-OR 列复现。

教学构造数据上的结果（`code/chapter-08.R` 第 6 节）：

```
各访视观测例数： 1029 961 907 855 806 / 1100
完成率：对照 70.9% ，试验 75.6% （书上表 1.6 为 70% / 75%）
visit 5 的 logit LS 均值：对照 0.08 ，试验 0.26
log-OR： 0.17 ，OR = 1.19
可用病例（visit 5）的 log-OR： 0.17 ，OR = 1.18
自助法（B = 200）：
  log-OR 的自助法 SE： 0.13
  Wald p： 0.184
```

方向与书上一致：两组在最后一次访视上没有显著差异（书上 $p=0.1454$，这里 $p=0.184$）。数值不能对照——数据是模拟的。

### 8.5.2 失眠症（连续型结局）

失眠症的主要疗效变量是 TST，五次基线后访视。因为 SQS 与 MSS 有缺失，不能当协变量，最终只能用基线 MSS 与治疗×访视。

原书表 8.3（印刷页 392）：

| TRT | LSMEANS | SE | 组间差 | SE | p |
|---|---|---|---|---|---|
| 1 | 62.4 | 4.7 | | | |
| 2 | 83.6 | 5.3 | 21.3 | 7.4 | 0.0039 |

核对：

```
-- 表 8.3 --
83.6 - 62.4 = 21.2 ，书上印 21.3（舍入）
无相关时 SE_diff = sqrt(4.7^2 + 5.3^2) = 7.084 ，书上印 7.4
要得到 7.4，两组 LS 均值的相关系数需为 -0.092
t = 21.3 / 7.4 = 2.878 ，正态 p = 0.004 ，书上印 0.0039
```

三个数都自洽：21.3 与 21.2 的差是舍入（62.35 与 83.64 可以同时给出 62.4、83.6、21.3）；SE 7.4 比独立情形的 7.08 略大，对应两组 LS 均值轻微负相关（$r=-0.09$），这在共享同一个残差方差估计时很常见。

与原书第 6 章的 MI 结果（表 6.2 的方法 3，19.2888，$p=0.0025$）相比，DR 给出 21.3（$p=0.0039$）——均值差 2 分，结论一致（都有显著差异）。

教学构造数据上（`code/chapter-08.R` 第 4 节）：

```
visit 5 的组间差（真值 26）：
  可用病例（不做任何加权）：         27.37
  IPW：                             27.56
  DR（填补模型 = 最终模型）：        27.56
  DR（填补模型含辅助变量 base_tst）： 27.99
  完全数据下的 LS 均值差：           26 （数据生成时设定）
```

DR 的 27.99 最靠近真值 26；可用病例 27.37 与 IPW 27.56 居中。差距不大，因为这份模拟的缺失机制很温和（第 5 次访视还有 51% 的人）。**如果缺失率更高、缺失与结局的关系更强，几种方法的差距会拉大。**

---

## 教学补充：DR 不是 MNAR 方法

这一节的内容原书**没有**，但它是我见过的关于 DR 最常见的误读，必须单独讲清楚。

### 一句话

**双重稳健（doubly robust）里的「稳健」，稳健的是模型设定，不是缺失机制。**

### 为什么容易混

第 7 章刚讲完 MNAR，这一章紧接着说「DR 让你对模型写错不敏感」。两句话放在一起，很容易读成「DR 可以对付 MNAR」。

但式 (8.5) 的推导里，**MAR 被用了一次**：把 $r_i$ 的条件期望从「给定 $y_i,\mathbf X_i$」降到「给定 $\mathbf X_i$」。这一步不成立，第二项的期望就不是零，整个相合性证明就断了。

### 三者的关系

| 方法 | 对缺失机制的假定 | 对模型误设的保护 |
|---|---|---|
| 完整病例 / 可用病例 | MAR（而且假定得比 MMRM 更强） | 无 |
| MMRM | MAR | 无（但协方差结构有一定容错） |
| MI | MAR | 填补模型与分析模型都必须对 |
| **DR** | **MAR** | **缺失模型与填补模型有一个对就行** |
| PMM / δ 调整（第 7 章） | MNAR（假设由你指定） | 无（假设本身就是风险） |

DR 在第二列与 MMRM、MI 一样，都是 MAR；它在第三列比 MMRM 与 MI 强。**两列不能互换。**

### 与 E9(R1) 的对接

E9(R1) 的伴发事件框架里，DR 是一个**估计方法**，不是一个估计目标。它回答的是「在 MAR 这个假定下，怎么估得更稳」，而不是「缺失值应当怎么处理」。

所以：

- 如果你的估计目标是 **treatment policy**（不论是否停药都算治疗效应），MAR + DR 是一个合理的方法组合；
- 如果你的估计目标是 **hypothetical**（假如没人停药会怎样），你需要的是第 7 章的 CR / J2R / CIR，DR 帮不上忙；
- 如果你的估计目标是 **composite** 或 **while on treatment**，DR 也不是那个工具。

DR 与第 7 章的关系是**并列**而不是**替代**：MAR 主分析用 MMRM 或 MI 或 DR，敏感性分析用第 7 章的 PMM。DR 可以作为主分析的另一个选项（比如当你不确定缺失模型写对没有时），但它不能替代敏感性分析。

**教学补充：** 如果你在 SAP 里写「主分析用 DR 方法，因为它对模型误设稳健」，审稿人会问的下一个问题是「那 MNAR 呢？」。正确的写法是「主分析用 DR（MAR），敏感性分析用 J2R / δ 调整（MNAR），两者共同支持结论的稳健性」。

---

## 案例：审阅一份 DR 分析

下面是一份 DR 分析报告的审阅清单，六步。数字用教学构造数据（`code/chapter-08.R` 第 4 节）。

### 第一步：估计目标是不是 MAR？

报告写「DR 方法对缺失模型与填补模型的误设都稳健，因此结果可靠」。

**审阅意见**：这句话把两件事混了。DR 假定 MAR。请补一句「本分析假定 MAR，敏感性分析见附件 X（J2R / δ 调整）」。

### 第二步：Z 与 F 分对了吗？

报告列出：$\mathbf Z=\{\text{trt},\text{visit},\text{trt}\times\text{visit}\}$，$\mathbf F=\{\text{base\_mss}\}$。

**审阅意见**：`base_mss` 只进填补模型、不进最终模型，这是对的——它不是我们关心的协变量。但要确认：有没有哪个**预测缺失**的变量被漏掉了？比如研究中心、基线严重度分层。`code/chapter-08.R` 的模拟里，缺失依赖 `base_mss` 与前一次的观测值，而填补模型恰好包含了这两者。如果真实数据里缺失还依赖别的东西，$\pi$ 模型就写错了。

### 第三步：缺失模型是不是逐访视、条件在前面的访视上？

报告写「用 logistic 回归估计被观测概率」。

**审阅意见**：太笼统。要看到：每次访视一个模型、只用前一次仍被观测到的人、变量包含第 0 到 $j-1$ 次访视的观测值。如果只跑了一个「是否退出」的模型，那不是这里的 $\pi_{ij}$。

### 第四步：权重是连乘的吗？

报告写「权重为 $1/\hat\pi_{ij}$」。

**审阅意见**：要确认 $\hat\pi_{ij}$ 是连乘后的**无条件**概率，不是当次的条件概率。第 8.2.2 节算过：用条件概率，第 5 次访视的组间差会从 27.99 偏到 28.34。

### 第五步：SE 是自助法算的吗？重抽的单位是什么？

报告写「标准误由自助法给出，B = 100」。

**审阅意见**：两个问题。
（a）重抽的单位是不是**受试者**？如果是按行重抽，SE 会偏小。
（b）B = 100 够不够？看变异系数：这份模拟里 CV = 0.105。如果 CV 明显大于 0.1，建议加到 200 以上。

还要确认：每次自助是不是**把四步全做了一遍**，包括重新估 $\pi$。如果 $\pi$ 固定不变，SE 仍然偏小。

### 第六步：结果与 MMRM / MI 比，差多少？差得合理吗？

报告写「DR 估计的组间差为 27.99（SE 4.06），MMRM 为 26.8，MI 为 27.1」。

**审阅意见**：三个数都在 26 附近，方向一致，差距在 SE 的量级内——合理。如果 DR 与 MMRM 差了 2 个 SE 以上，要么缺失模型写错了，要么数据里有 DR 处理不了的东西（比如非单调缺失），要查。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　手算表 8.1</div>
<p>用表 8.1 的九个受试者：(a) 算出完整病例均值与 IPW 估计；(b) 如果把 C 组第三个受试者（原本缺失）改成观测到、$y=3$，IPW 估计变成多少？(c) 这个变化说明了 IPW 的什么性质？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 完整病例：$(1+2+2+2+3+3)/6=13/6\approx2.167$。IPW：$18/9=2.000$。</p>
<p>(b) C 组三人全观测，$\pi_C=1$，权重各为 1。加权和 $3+2+2+2+3+3+3=18$，权重和 $3+1+1+1+1+1+1=9$，估计仍为 <strong>2.000</strong>。</p>
<p>(c) 新来的那个人 $y=3$，恰好等于 C 组的期望结局，所以它不改变估计。这说明 IPW 只依赖「每个协变量水平内的加权平均」，新增一个与该水平均值相同的人不携带新信息。反过来说，如果新来的人 $y=5$（偏离组内均值），估计会变——IPW 对组内变异是敏感的。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　IPW 什么时候等于完整病例分析</div>
<p>如果缺失模型只包含分析模型里已有的变量（本例只有 <code>trt</code>），为什么 IPW 会退化成完整病例分析？请从加权最小二乘的正规方程出发说明。</p>
<details><summary>展开答案</summary>
<div>
<p>分析模型是 $y=\beta_0+\beta_1\text{trt}+\varepsilon$。缺失模型只含 <code>trt</code> 时，$\hat\pi$ 在组内是常数：对照 0.61、试验 0.60（见 R 输出）。</p>
<p>加权最小二乘的正规方程是 $\sum_i w_i x_i(y_i-x_i^{\mathrm T}\beta)=0$。权重 $w_i$ 在组内为常数，等价于对每一组整体乘一个标量。设对照组权重 $c_0$、试验组 $c_1$，则正规方程变成</p>
<p>$$c_0\sum_{i\in 0}x_i(y_i-x_i^{\mathrm T}\beta)+c_1\sum_{i\in 1}x_i(y_i-x_i^{\mathrm T}\beta)=0 .$$</p>
<p>对含截距与组别哑变量的模型，每一组内部 $\sum x_i(y_i-x_i^{\mathrm T}\beta)=0$ 都成立（组内均值相等），所以两组的方程各自为零，与 $c_0,c_1$ 无关。因此解就是普通最小二乘的解，也就是完整病例分析。</p>
<p>一般规律：<strong>权重在分析模型的设计阵张成的空间内为常数时，加权不改变估计</strong>。所以「缺失模型只放分析模型的变量」= 白做。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　证明 DR 与 IPW 何时相同</div>
<p>用「DR = 在全集 $S$ 上做 IPW，再投影到 $\mathbf Z$」这个结论，证明：当填补模型的设计阵等于最终模型的设计阵时，DR 与 IPW 完全同值。</p>
<details><summary>展开答案</summary>
<div>
<p>设填补模型的设计阵为 $S$，最终模型为 $\mathbf Z$。DR 的估计是 $\hat\beta=(Z^{\mathrm T}Z)^{-1}Z^{\mathrm T}\mu^{ipw}$，其中 $\mu^{ipw}=S\hat\gamma$，$\hat\gamma$ 是加权回归 $y\sim S$ 的解。</p>
<p>若 $S=Z$，则 $\hat\beta=(Z^{\mathrm T}Z)^{-1}Z^{\mathrm T}Z\hat\gamma=\hat\gamma$，正是 IPW 的解。</p>
<p>R 输出里「DR（填补模型 = 最终模型）：27.56」与「IPW：27.56」逐位相同，就是这个特例。</p>
<p>推论：DR 的额外好处全部来自 $S$ 比 $Z$ 多出来的那些列（$\mathbf F$）。如果 $\mathbf F$ 是空的，DR 只是 IPW 的一个更贵的写法。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　第二项的期望</div>
<p>式 (8.5) 的第二项期望为零，推导里哪一步用上了 MAR？如果缺失机制是 MNAR，这一步会怎样失败？</p>
<details><summary>展开答案</summary>
<div>
<p>关键一步是把 $E\left[\left(\frac{r_i}{\hat\pi_i}-1\right)\hat E(\cdot)\right]$ 写成 $E\left(\frac{r_i}{\hat\pi_i}-1\middle|\mathbf X_i\right)E[\hat E(\cdot)]$——把 $r_i$ 的条件期望从「给定 $y_i,\mathbf X_i$」降到「给定 $\mathbf X_i$」。这要求 $r_i\perp y_i\mid\mathbf X_i$，也就是 MAR。</p>
<p>若为 MNAR，$\Pr(r_i=1\mid y_i,\mathbf X_i)\ne\pi_i(\mathbf X_i)$，于是 $E\left(\frac{r_i}{\pi_i}-1\middle|\mathbf X_i\right)=\frac{\Pr(r_i=1\mid\mathbf X_i)-\pi_i}{\pi_i}\ne0$（因为 $\Pr(r_i=1\mid\mathbf X_i)$ 要对 $y_i$ 积分，而缺失概率依赖 $y_i$）。第二项不再为零，相合性证明断了。</p>
<p>注意：这不意味着「DR 在 MNAR 下一定更差」——只是它不再有理论保证。实践里 DR 在轻度 MNAR 下可能仍然可用，但那是经验，不是定理。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　SE 塌到零</div>
<p>R 输出里「填补模型 = 最终模型」时，模型自带的 SE 是 $3.97\times10^{-14}$。为什么？如果换成「填补模型含 base_tst」，SE 变成 2.15，为什么仍然不能用？</p>
<details><summary>展开答案</summary>
<div>
<p>第一种情形：$m^*$ 是 $y$ 在 $S$ 上的加权回归拟合值，而 $S=Z$。最终模型是 $m^*\sim Z$，$m^*$ 本来就落在 $Z$ 的列空间里，回归残差是浮点误差（$5\times10^{-13}$），残差方差约为零，SE 自然是 $10^{-14}$ 量级。</p>
<p>第二种情形：$S$ 比 $Z$ 多一列 `base_tst`，$m^*$ 不再落在 $Z$ 的列空间里，残差正常（27.3）。但这个 SE 只反映「$m^*$ 作为数据时的抽样误差」，没有反映「$m^*$ 本身是估出来的」这件事。$m^*$ 的估计误差（来自 $\hat\gamma$ 与 $\hat\pi$）完全没进入这个 SE，所以它只有自助法的 53%。</p>
<p>结论：只要第 3 步的反应值是前面估出来的，标准输出就不能用。这不是「稍微偏小」，是「系统性错误」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　重抽的单位</div>
<p>为什么自助法要重抽受试者，而不是重抽「受试者 × 访视」的行？如果按行重抽，SE 会偏大还是偏小？</p>
<details><summary>展开答案</summary>
<div>
<p>同一个人五次访视的观测是相关的（同一个体、同一段治疗）。按行重抽会打散这个相关结构：一个人可能第 1 次访视被抽中两次、第 3 次一次也没抽中，于是「个体内相关」在自助样本里被削弱了。</p>
<p>个体内相关被削弱 → 有效样本量被高估 → <strong>SE 偏小</strong>。在极端情形（个体内相关接近 1）下，按行重抽会把 SE 低估到接近「独立观测」的水平，而真实 SE 要大得多。</p>
<p>正确做法是整群自助：抽受试者，把这个人所有的访视一起带进来。原书的 <code>PROC SURVEYSELECT DATA=maniah SAMPSIZE=1100</code> 抽的就是 1100 个受试者，是对的。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　开方合并</div>
<p>附录 8.A 里 <code>prob_2=SQRT(prob_2)</code> 之后又写 <code>prob_1=prob_2; prob_2=prob_1*prob_2;</code>。请说明这两步合起来做了什么，以及它隐含了什么假定。</p>
<details><summary>展开答案</summary>
<div>
<p>设开方前 <code>prob_2</code> 是 $p_{12}=\Pr(\text{第 1、2 次都观测})$。开方后 <code>prob_2</code> 变成 $\sqrt{p_{12}}$，赋给 <code>prob_1</code>；然后 <code>prob_2 = prob_1 * prob_2</code> 变成 $\sqrt{p_{12}}\cdot\sqrt{p_{12}}=p_{12}$。</p>
<p>所以结果：<code>prob_1</code> $=\sqrt{p_{12}}$，<code>prob_2</code> $=p_{12}$。也就是说，把「两次都观测」的概率平均分摊到两次访视上。</p>
<p>隐含假定：<strong>两次访视的退出风险相同</strong>（$p_1=p_2=\sqrt{p_{12}}$）。如果第 1 次访视后有一段高风险期（比如允许因不耐受退出），$p_1$ 会明显小于 $p_2$，开方就会低估 $p_1$、高估 $p_2$。</p>
<p>这个操作只在「第 1 次访视的 logistic 不收敛」时用，是一个补救措施，不是标准步骤。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　表 8.2 能不能复现</div>
<p>用表 8.2 印刷的 LSMEANS 0.5 与 0.7 算 $\exp$，得到 1.6 与 2.0，而书上印的是 1.7 与 2.1。这是错误吗？请给出判断依据。</p>
<details><summary>展开答案</summary>
<div>
<p>不是错误，是舍入链。取真值 0.52 与 0.72（都四舍五入到印刷的 0.5 与 0.7）：</p>
<p>$\exp(0.52)=1.682\to1.7$，$\exp(0.72)=2.054\to2.1$，差 $0.20$，$\exp(0.20)=1.221\to1.2$，与印刷的 1.7、2.1、1.2 全部吻合。</p>
<p>再验 p：$p=0.1454$ 要求 $|t|=1.456$，$SE=0.20/1.456=0.137$，四舍五入到一位小数正是印刷的 0.1。</p>
<p>判断依据：<strong>三个数（OR 列、差、p）在同一个隐含真值下同时成立</strong>，而任取印刷值直接复算会得到一组不一致的数。这说明印刷值来自更高精度的真值，不是打错。</p>
<p>但这也提醒你：<strong>不要拿印刷的表反算</strong>。要用就用全精度输出。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　协变量有缺失怎么办</div>
<p>一项试验想用 Vansteelandt 方法，但某个关键预后变量（基线严重度）有 8% 缺失。有哪些选择？各自代价是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>Vansteelandt 方法的硬条件是「任何协变量都不得含缺失值」。三条路：</p>
<p><strong>一、丢掉这个变量。</strong> 代价：如果它既预测结局又预测缺失，$\pi$ 模型与填补模型都会漏掉关键项，DR 的保护变弱（两个模型可能同时错）。</p>
<p><strong>二、先做单一填补，再跑 DR。</strong> 代价：单一填补不传递填补的不确定性，SE 会偏小；而且填补模型本身的误设会直接进入 DR，破坏「两次机会」的结构（此时两个「机会」共享同一个填补模型）。</p>
<p><strong>三、换方法。</strong> MI 可以处理协变量缺失，代价是失去 DR 的稳健性。原书 8.5.2 节承认这一点：协变量缺失多时，Vansteelandt 方法「不及 MI」。</p>
<p>实务上最常见的做法是<strong>二</strong>，但必须在 SAP 里写明填补方法与敏感性分析。如果缺失比例高（比如超过 20%），应该考虑<strong>三</strong>。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　方案驱动的退出</div>
<p>某项躁狂症试验规定「YMRS 评分超过 30 分必须停药」。这条规定对 IPW 与 DR 各意味着什么？</p>
<details><summary>展开答案</summary>
<div>
<p>停药是<strong>确定性的</strong>：给定 YMRS 评分，退出与否没有随机性。此时「被观测到的概率」$\pi_i$ 不是一个概率机制的产物，而是一个阈值规则的产物。</p>
<p>对 IPW：逻辑直接失效。IPW 的整个论证建立在「$r_i$ 是从一个概率分布里抽出来的」之上；如果 $r_i$ 是 $y_i$ 的确定性函数，$\pi_i$ 就只能取 0 或 1，逆权重要么是 1 要么无穷大。原书 8.2.3 节点了一句：「估计得贴近 0 或 1 的概率，可能只反映了缺失值产生机制的非概率性质。」</p>
<p>对 DR：同样失效。DR 的相合性证明要求 $E\left(\frac{r_i}{\pi_i}-1\middle|\mathbf X_i\right)=0$，这个等式在确定性退出下不成立——因为 $\Pr(r_i=1\mid \mathbf X_i)$ 需要对 $y_i$ 积分，而 $r_i$ 由 $y_i$ 决定，MAR 本身就不成立（缺失依赖未观测的 $y$，是 MNAR）。</p>
<p>正确做法：把「YMRS &gt; 30 停药」写成一个<strong>伴发事件</strong>，用第 7 章的 composite 或 hypothetical 策略处理，而不是硬套 IPW/DR。</p>
</div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 双重稳健 | doubly robust (DR) | 缺失模型与填补模型有一个对就相合。 |
| 逆概率加权 | inverse probability weighting (IPW) | 按被观测概率的倒数加权。 |
| 完整病例分析 | complete case analysis | 只用所有变量都观测到的人。 |
| 可用病例分析 | available case analysis | 每次访视用当时仍在数据里的人。 |
| 伪人群 | pseudo-population | IPW 造出的加权总体，人数不变、份量变。 |
| 缺失模型 | missingness model | 给出 $\pi_{ij}$ 的模型。 |
| 填补模型 | imputation model | 给定观测数据时缺失数据的模型，也叫 POD 模型、倾向模型。 |
| 最终分析模型 | final analysis model | 无缺失时本会用的模型。 |
| 增广项 | augmentation term | 式 (8.4) 的第二项。 |
| 得分函数 | score function | $U_\theta(\cdot)$。 |
| 估计方程 | estimating equation | 令某个和为零来解参数。 |
| 相合 | consistent | 样本量趋于无穷时收敛到真值。 |
| 渐近无偏 | asymptotically unbiased | 同上，偏倚随 $n$ 趋于零。 |
| 极端权重 | extreme weight | $\pi$ 很小时的 $1/\pi$。 |
| 权重截断 | weight truncation | 把超过某阈值的权重压到阈值。 |
| 有效样本量 | effective sample size (ESS) | $(\sum w)^2/\sum w^2$。 |
| 非参数自助法 | non-parametric bootstrap | 有放回重抽，不假定分布。 |
| 整群自助法 | cluster bootstrap | 抽整群（这里是受试者），不是抽行。 |
| 变异系数 | coefficient of variation | 这里是 SE 估计的组间 SD 与均值之比。 |
| 单调缺失 | monotone missingness | 一旦缺失，其后全缺失。 |
| 准分离 | quasi-complete separation | logistic 不收敛的常见原因。 |
| 最小二乘均值 | least-squares mean (LSMEANS) | 协变量取均值时的模型预测。 |
| 二项表示法 | binomial notation | 把概率写成「成功数/试验次数」。 |
| 伴发事件 | intercurrent event | E9(R1) 的概念；DR 不处理它。 |

## 易错点

- **把「双重稳健」读成「对 MNAR 稳健」。** 它假定 MAR，稳健的是模型设定。这是本章最常见、后果最严重的误读。
- **以为「两次机会」是「两个模型可以都写错一点」。** 推导要求至少一个**正确**，不是「两个都差不多」。
- **把「相合」读成「有限样本无偏」。** 演示 8.2 里 DR 的残余偏倚是 −0.006，不是零。
- **缺失模型只放分析模型已有的变量。** 此时 $\hat\pi$ 在组内是常数，IPW 退化成完整病例分析，等于什么都没做。
- **把条件概率当权重用。** 必须连乘成无条件概率；否则第 5 次访视的估计会偏。
- **第 2 步不加权。** 只有加权才能让式 (8.8) 的第一项恰好消失，整个化简才成立。
- **第 3 步又加了权。** 第 3 步的反应值已经是模型拟合值，每人一条，不需要再加权。
- **用模型自带的标准误。** 它可能小到 $10^{-14}$，也可能只有自助法的一半。只要第 3 步的反应值是估出来的，标准输出就不能用。
- **自助法按行重抽。** 纵向数据要按受试者重抽，否则 SE 偏小。
- **自助法里固定 $\pi$ 不变。** 每次自助都要把四步全做一遍，包括重新估 $\pi$。
- **把 $\mathbf F$ 放进最终模型。** 会稀释治疗效应，而且估的不再是原来的估计目标。
- **把既关心又预测缺失的变量放进 $\mathbf F$。** 它必须进 $\mathbf Z$，三个模型都要用。
- **忽略单调缺失这条硬条件。** 非单调数据不能直接用这个宏。
- **以为 DR 一定比 IPW 有效。** 只有填补模型提供了真实信息时才更有效；两者设计阵相同时完全同值。
- **删掉拿到极端权重的受试者。** 他们恰恰是最像缺失者的人，删掉就有偏。可以截断，不能删除。
- **在方案驱动的退出上用 IPW/DR。** 缺失是确定性的，概率逻辑不成立。
- **忘了协变量不能有缺失。** 有缺失的协变量要么丢掉、要么先填补（并说明代价）。

## 原书问题记录

本讲的数字核对由 `code/chapter-08.R` 第 7 节完成。以下是**确证**的不一致。

**1. 附录 8.B 的自助法除数与 B 不符**（印刷页 400）。正文与代码片段 8.1 都取 $B=100$（`REP=100`），附录 8.B 的注释却写「B is 10」，代码写 `sumls=sumls/9`。若 $B=100$，除数应为 99。用 9 会把 SE 放大 $\sqrt{99/9}=3.317$ 倍。更严重的是，附录自己的说明是「the same estimate of the standard error as above in proc means」——`PROC MEANS` 的 `STDDEV` 用 $n-1=99$，所以除 9 得到的结果**不可能**与它相等。这是确证的计算错误。

**2. 附录 8.C 的自由度用了躁狂症的数字**（印刷页 407）。失眠症的最终模型 `tstc=base_mss trt visit trt*visit` 有 11 个参数，$640\times5=3200$ 行，df 应为 **3189**。附录 8.C 写 `probt(abs(t_value),5490)`，而 $5490=1100\times5-10$ 正是躁狂症（1100 例、10 个参数）的数字。数值影响可以忽略（$|t|=2.88$ 时 p 为 0.004003 vs 0.003992），但代码是错的，说明这一段是从躁狂症附录复制过来的。

**3. SAS 代码片段 8.3 与正文对不上**（印刷页 384）。片段写 `DATA=maniah`，却带 `BY replicate` 并引用 `r_1`。`maniah` 是横表原始数据，既没有 `replicate` 也没有 `r_1`；这两个变量都在 `ymrs_boot_samples` 里（由片段 8.1、8.2 生成）。而正文说这个片段是「run on the original data (maniah dataset)」。代码与正文必有一处错，按字面无法运行。

**4. 8.5.1.1 的第一句说错了结局类型**（印刷页 383）。躁狂症一节的开头写「The following section will show the equivalent analysis for a continuous response.」——躁狂症是二分类结局，连续型是 8.5.2 失眠症。这句话是从下一节复制过来的。

**5. 附录 8.C 的开头注释写错了数据集**（印刷页 401）。失眠症的附录开头写「*The following code will run the Vansteelandt et al. method for the Mania dataset;」——应为 insomnia。同一处还写「(640 observations)」，640 是受试者数而不是观测数，但那是对的（`SAMPSIZE=640`），只是措辞。

**6. 附录 8.A 第 3 次访视的 CLASS 语句与 MODEL 不匹配**（印刷页 394）。`CLASS trt resp_0 resp_1 country;` 声明了 `resp_1`，而 `MODEL r_3= base_ymrs resp_0 resp_2 trt country;` 用的是 `resp_2`。`resp_2` 因此被当成连续变量进入模型。数值上无影响（0/1 变量作为连续变量与两水平因子张成同一列空间），但是笔误。同页第 4、5 次访视的 CLASS 语句都是对的。

**7. 8.4.2.4 第 5 条的标题与内容不符**（印刷页 382）。标题是「Binary covariates」，内容却是「The macro allows categorical or continuous covariates.」——应为「Covariates」或「Types of covariates」。第 6 条「Binary responses」讲的是「binary or continuous outcomes」，标题也不够准确，但至少沾边。

**8. 附录 8.C 说失眠症第 1 次访视「完全观测」，与表 1.3 矛盾**（印刷页 401 vs 印刷页 24）。附录写「First visit was fully observed and so proc logistic cannot be run」，据此令 $\pi_{i1}=1$。但表 1.3 给出失眠症第 1 次访视（Week 1）累计退出 **6% / 6%**，图 1.12 的退出队列也给出 Week 1 的 6%。两者不能同时成立。可能作者在分析用的数据集里删掉了这 6% 的受试者（那就成了一次未交代的完整病例筛选），也可能是笔误。原书没有说明。

**已核对为自洽的部分**：表 8.1 九个受试者的全部数字（完整病例 13/6、IPW 2、权重和 9）；表 8.2 在一位小数精度内（含 $p=0.1454$ 反解出的 $SE=0.137$）；表 8.3 的三个数（21.3 是舍入，SE 7.4 对应两组 LS 均值 $r=-0.09$）；式 (8.4)–(8.9) 的全部推导；8.2.2、8.2.3、8.3.2、8.3.3 四张清单与正文一致。

**一处需要提醒读者、但不是错误的地方**：表 8.2 的 OR 列不能由同表的 log-OR 列直接复算（$\exp(0.5)=1.6$ 而非 1.7）。这是舍入链造成的，见练习 8.8。

## 复习清单

- [ ] 我能说出 DR 的三个模型，以及哪两个是「两次机会」、哪一个是前提。
- [ ] 我能手算表 8.1 的完整病例均值与 IPW 估计，并解释方向。
- [ ] 我能写出 IPW 的估计方程，并指出相合性只依赖哪一个模型。
- [ ] 我能解释为什么 $\sum_i r_i/\pi_i$ 的期望等于 $N$。
- [ ] 我能说出 IPW 的三条局限，并解释「截断可以、删除不行」。
- [ ] 我能说明方案驱动的退出为什么让 IPW 的逻辑失效。
- [ ] 我能写出 DR 估计方程的两项，并解释增广项对观测者与缺失者各做什么。
- [ ] 我能复述式 (8.5) 到 (8.6) 的推导，并指出 MAR 用在哪一步。
- [ ] 我能解释「两个模型都错时 DR 退化成完整病例」。
- [ ] 我能把一组协变量分成 Z 与 F，并处理「既关心又预测缺失」的变量。
- [ ] 我能复述 Vansteelandt 四步，并说明第 2 步加权、第 3 步不加权的原因。
- [ ] 我能证明式 (8.8) 的第一项在拟合值处恒为零。
- [ ] 我能用一句话概括 DR：「先在全集上做 IPW，再投影到 Z」。
- [ ] 我能说明什么时候 DR 与 IPW 完全同值。
- [ ] 我能写出纵向缺失模型的逐访视结构，并解释连乘的必要性。
- [ ] 我能解释 $\sqrt{\hat\pi_{ij}}$ 合并做了什么，以及它隐含的假定。
- [ ] 我能说出为什么「把 $m^*$ 当真数据」的 SE 不能用，并举出两种失效方式。
- [ ] 我能说明自助法要重抽受试者而不是行，以及为什么。
- [ ] 我能用变异系数判断 B 是否够用。
- [ ] 我能说出 Vansteelandt 方法对缺失模式的硬性要求，以及它在什么情况下不如 MI。
- [ ] 我能解释「对模型误设稳健」与「对缺失机制稳健」的区别。
- [ ] 我能说出 DR 在 E9(R1) 框架里的位置，以及它与第 7 章敏感性分析的关系。
- [ ] 我能对着表 8.2 判断它是否自洽，并说明为什么不能由印刷值反算 OR。
- [ ] 我能列出 DR 分析的六步审阅清单。

> **全书完。** 八章走完，这条线是：第 1–4 章建立问题与规划，第 5–6 章讲 MAR 下的两种主力方法（MMRM 与 MI），第 7 章把 MAR 拿掉、讲敏感性分析，第 8 章回到 MAR、讲一个对模型误设更稳的估计量。回到 [首页](index.html) 可以按需重读任意一讲。
