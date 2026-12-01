# 第 10 章　多重性

> 原书印刷页 181–202（PDF 物理页 196–217），偏移 +15。22 页，含 3 张表、5 张图、3 节技术附录。
>
> 第 9 章反复说「亚组越多，偶然异常的机会越大」，但一直没有正面处理这件事。这一章正面处理。Senn 的写法很特别：他把「怎么解决多重性」拆成**十六种说法**，每一条先当作战靶立起来，再逐条评估它错在哪、对在哪。
>
> 全章的骨架可以压成一句话：**多重性不是「检验做得太多」这个算术问题，而是「你想控制哪一类错误率」这个决策问题。选错目标，任何校正都救不了；选对目标，很多校正根本不必做。**

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么一个哮喘试验在没有任何欺诈的情况下就能产生「数十甚至数百种比较的可能性」，并写出 FWER 的定义；
2. 区分**个体效能**、**平均效能**、**析取效能**、**合取效能**四种效能，并说明为什么多重性下「效能」不是一个数；
3. 复述 10.2.1–10.2.3 三条说法各自的主张与反驳，指出它们共同忽略了什么；
4. 写出式 (10.1) 并说明 Bonferroni 不等式为什么对**任何**相关结构都成立；
5. 用 10.A.1 的公式复算「六个结局把 80% 压到 56%」，并说明这与「析取效能反而上升」为什么不矛盾；
6. 复算图 10.2：相关 $\rho$ 从 0.1 升到 0.9 时，$k=10$ 个结局的析取效能从 0.99 跌到 0.69；
7. 说明 Hotelling $T^2$ 一类的整体多元检验为什么把效能耗散在 14 个混合备择假设上；
8. 说明 O'Brien 秩和检验的「等权」为什么仍是一种任意选择，以及「容量得到流量的两倍权重」是怎么来的；
9. 说明裂区分析用于重复测量为什么是**虚假类比**；
10. 说明门控（gate-keeper）程序的逻辑，以及 O'Neill 论文标题**没有**说的那半句话；
11. 说明整体 $F$ 检验为什么在治疗多于三个时不能控制多重水平 $\alpha$；
12. 用 10.A.3 复算图 10.3 的条件错误率：第一个对比被钉在 0.01，第五个已到 0.47；
13. 区分**相干**（coherent）与**相容**（consonant），并给出一个「全局显著、单个都不显著」的例子；
14. 复述 Dawid 选择悖论：为什么贝叶斯后验与「是不是挑出来的最大值」无关；
15. 写出表 10.1 的九个格子，说明 PCER、FWER、FDR 三者分别在控制什么；
16. 复算表 10.3 的最小单侧 P = 0.0433，并说明为什么这个检验在揭盲前就可以从 Bonferroni 的计数里剔除；
17. 说明 Westfall 的悖论式主张到底主张了什么、**没有**主张什么。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| Ⅰ 类错误与显著性水平 | 第 4 讲 4.6 节 | $\alpha$ 是「原假设为真时拒绝它」的概率。 |
| P 值的定义 | 第 4 讲 4.6 节 | $P$ 是「原假设下出现至少这么极端结果」的概率。 |
| 检验效能 | 第 4 讲 4.7.6 节 | 备择为真时拒绝原假设的概率。 |
| 单侧与双侧 | 第 4 讲 4.6 节 | 双侧 5% 对应单侧 2.5%。 |
| 多元正态与相关系数 | 第 3 讲 3.7 节 | 相关结构决定联合分布。 |
| 闭合检验的思想 | 第 9 讲 9.2.2 节 | 先看整体，整体不显著就不许下结论。 |
| 贝叶斯后验 | 第 4 讲 4.3 节 | 后验 ∝ 先验 × 似然。 |
| 重复测量与裂区 | 第 8 讲 8.5 节 | 时间不能随机化。 |

**本章需要的数学**：正态分布的分位数、二项与超几何分布、一点积分（10.A.2、10.A.3）、Boole 不等式。全部可以在纸面上推完。

**本章需要的软件**：`code/chapter-10.R` 只用 base R，运行环境 R 4.6.0。全部数值已实跑。

---

## 10.1 背景

### 10.1.1 一个试验能问出多少个问题

Senn 的开场极其朴素：**最简单的临床试验是一个治疗对一个对照、回答一个定义明确的问题。** 然后他立刻把这个画面拆掉。

设想我们要知道某个药能不能改善哮喘患者的肺功能。可以测的连续性结局有：

- **FEV₁**（第 1 秒用力呼气容积）
- **FVC**（用力肺活量）
- **PEF**（呼气峰流速）
- **RAW**（气道阻力）

**这些指标一天之内可以测很多次。** 再加上患者视角的：哮喘发作的严重程度、发作频率、一般的呼吸困难、睡眠质量。再加上耐受性：震颤、心率、收缩压、舒张压、QT 间期、血钾。再加上任何副作用。

然后是治疗维度：安慰剂、标准疗法、若干剂量。然后是亚组——第 9 章已经论证过，研究亚组效应有正当理由，而这样的亚组可以很多。

**这些加起来，就是「数十甚至数百种比较的可能性」。**

关键在于：**这里没有任何人作弊。** 每一项测量都是合理的，每一个亚组都是事先想好的，每一个剂量都是剂量探索该有的。多重性不是从坏习惯里长出来的，它是从**「一个试验本来就该回答很多问题」**这个事实里长出来的。

### 10.1.2 FWER：把「至少犯一次」写成公式

用假设检验的语言：

> 随着我们进行的检验越来越多，至少犯一次 Ⅰ 类错误的概率也随之增大。至少犯一次 Ⅰ 类错误的这一概率有时被称为**族错误率**（family-wise error rate，FWER）。

写成式子。设做了 $m$ 个检验，第 $i$ 个的原假设为 $H_{0i}$，事件 $A_i$ = 「第 $i$ 个检验犯了 Ⅰ 类错误」，则

$$
\mathrm{FWER}=P\left(\bigcup_{i=1}^{m}A_i\right)
$$

而单个检验的 Ⅰ 类错误率是 $P(A_i)=\alpha$。**控制每一个 $P(A_i)$ 并不控制并集的概率**——这正是全章要处理的落差。

Senn 把这个落差讲成一句很狠的话：

> 如果一项试验中所有治疗都完全相同，而我们进行极为大量的显著性检验……那么其中某个检验显著的可能性就变得极高。因此，仅仅得到这样一个结果，似乎很难据以断定存在差异。

### 10.1.3 四种效能

这是本章唯一一段「先把定义摆好」的地方，后面十六条说法都要靠它。

| 效能 | 定义 | 什么时候关心 |
|---|---|---|
| **个体效能**（individual power） | 拒绝某一个特定假设的概率 | 单个终点、单个亚组 |
| **平均效能**（average power） | 正确拒绝的假假设的**平均个数** | 筛查、基因表达 |
| **析取效能**（disjunctive power） | 至少拒绝一个假假设的概率 | 监管：至少有一个终点显著 |
| **合取效能**（conjunctive power） | **全部**目标假设都被拒绝的概率 | 「每个亚组都要证明有效」 |

**教学补充：为什么「效能」在多重性下不是一个数。** 同一个试验、同一批数据，四个效能可以是四个完全不同的数。举个后面会复算的例子：五个结局、每个都有真实效应、彼此独立、单个检验效能 80%。此时

- 个体效能 = 0.80
- 析取效能 = $1-(1-0.80)^5$ = 0.99968
- 合取效能 = $0.80^5$ = 0.328

**「这个试验的效能是多少」这个问题，不先说是哪一种效能，就没有答案。** 这也是为什么 10.2.4 节说「Bonferroni 削弱效能」时，必须补一句「削弱的是个体效能，不是析取效能」。

---

## 10.2 十六种说法

Senn 的十六个小节标题全部是**陈述句**，而且多数是他要反驳的流行说法。这一点在阅读时必须记住——**小节标题不是他的结论**。

### 10.2.1 「每项试验只应有一个显著性检验」

**主张**：如果目标是让每项试验至少犯一次 Ⅰ 类错误的概率不超过 $\alpha$，最省事的办法就是**只做一次规模为 $\alpha$ 的检验**。指定一个主要结局变量，只检验它，且必须在获得数据之前申明。

**支持这个做法的现实理由**（注意：不是统计理由）：临床试验的规划极其复杂，只有目标极其明确才可能做好。想用一个试验回答两个问题，就不可能对每个问题都作出最优设计；试图回答多于一个问题，设计出来的试验可能对哪一个都回答不好。

**反驳**（Lindsey 1999）：

> 在药物开发中我们通常有许多想要回答的问题，从现实（经济）和伦理上讲，都有必要尽可能高效地回答这些问题。如果因为某些问题无法被完美回答……或者因为担心至少犯一次 Ⅰ 类错误的概率会增大，就拒绝查看同一项试验中可以一定程度回答的其他问题，那是荒唐的。

**Senn 的立场**：他两边都不完全站。他承认「一个试验回答一个问题」在设计上是对的，但他不接受「因此就不许看别的」。第 10.2.3 节之后的所有讨论，都是在这个夹缝里展开的。

### 10.2.2 「控制每项试验至少犯一次 Ⅰ 类错误的概率无关紧要」

**主张**：无论做多少个检验，**单个检验**犯 Ⅰ 类错误的概率都不会增大。所以只要把所有做过的检验都报告出来，读者甘苦并受、既看显著也看不显著，就没有问题。

括号里 Senn 自己加了一个重要限定：**即便持这种观点，只选择性报告显著的那些、无视其余，确实会造成偏倚。** 但只要把要做哪些检验写进方案，监管方就能核查「这些、且仅这些」检验被执行了。

**反驳**：各检验之间不可避免地会发生某种**心理筛选**。检验一多，这个筛选就会受「显不显著」影响，于是我们会过分强调显著的结果。要避免这个危险，筛选必须在结果出来**之前**完成——但那又绕回了 10.2.1。

**这一段的分量**：它把问题从「概率」挪到了「人」。多重性的危害不只在数学上，更在于**看结果的人会不自觉地挑**。这也是为什么 10.2.8 节的门控程序虽然统计上说得通，Senn 仍然保留意见。

### 10.2.3 「该问题可通过构造整体测量来处理」

**主张**：在检验之前先把各测量**合并**成一个分值。生活质量量表就是标准做法：提出 $n$ 个问题，合成一个指数。重复测量同理：$n$ 个时点的疼痛评分合成一个（常用的 SPID = 疼痛强度相对基线的差值之和）。

**监管上的前提**：必须在方案里**确切规定**汇总的形式（Gamble 等 2017）。否则申办方可以等结果出来再挑一种合并方式——那就等于把成功概率攥在自己手里。

**两条非议**：

1. **只有当我们想做的是「对所有患者的整体决策」时，它才最合理。** 如果不同患者有不同优先考虑，把个体测量合并成单一整体统计量就是**销毁信息**。
2. **即便承认整体决策重要，决策者们对「该怎么合并」也分歧巨大。** Hilden（1987）更进一步：要让患者能作出理性决策，就**不应**代表所有患者在总体上合并；如果坚持用显著性检验作这类决策，就应当允许**每位患者自行指定**合并方式。

**教学补充**：第 2 条其实是第 9 章「亚组」问题的镜像。第 9 章问「效应是否因人而异」，这里问「**权重**是否因人而异」。两者都指向同一个结论：**单一汇总统计量隐含了一个「大家都一样」的假设，而这个假设通常没有被检验过。**

### 10.2.4 「比较多项结局时，应作 Bonferroni 校正」

这是全章最长、也最重要的一节。先把算术摆清楚。

设 $n$ 个检验，每个在水平 $\alpha$ 上进行。**若各检验相互独立**，至少犯一次 Ⅰ 类错误的概率是

$$
1-(1-\alpha)^n \tag{10.1}
$$

若各检验正相关（临床结局通常如此），这个概率**低于**式 (10.1)；若负相关，则**高于**式 (10.1)。

**Bonferroni 不等式**：无论相关结构如何，若每个检验在 $\alpha/n$ 水平上进行，则

$$
\mathrm{FWER}=P\left(\bigcup_{i=1}^{n}A_i\right)\le\sum_{i=1}^{n}P(A_i)=n\cdot\frac{\alpha}{n}=\alpha
$$

这就是全部证明——**一行 Boole 不等式**。它不要求独立，不要求正态，不要求任何东西。这也是 Bonferroni 至今仍在用的唯一理由：**它不需要假设。**

（历史上，Carlo Emilio Bonferroni，1892–1960，是率先建立这个不等式的意大利数学家。Dewey 1998 给出了他论文的英文摘要与传略。）

#### 三条批评

**第一条：个体效能被削弱。** Senn 给的算例：单个检验在 5%（双侧）下有 80% 效能，对六个结局施加 Bonferroni 校正，单个检验的效能降到 **57%**。

`code/chapter-10.R` 第 3 节复算：

```text
  k = z(0.975) + z(0.80) = 1.9600 + 0.8416 = 2.8016
  n        临界值 z(1-a/2n)   个体效能
  1        1.9600            0.8000
  2        2.2414            0.7123
  3        2.3940            0.6582
  5        2.5758            0.5893
  6        2.6383            0.5649
  10       2.8070            0.4978
  20       3.0233            0.4123
  30       3.1440            0.3660
  40       3.2272            0.3352
```

复算是 **0.5649**，书上印 0.57。差在舍入：书上的算例用 $k=2.8$ 而非 2.8016，得到 $P(z>-0.162)=0.5643$。**两种算法都给出 56%，不是 57%。** 这一处记为原书问题 #44。

**但关键在后面**：至少一个显著的效能——**析取效能**——并不会被削到这种程度。事实上，**随着受检终点数目的增加，至少一个终点显著的效能很容易反而增大。**

#### 交互演示：个体效能与析取效能的分道扬镳

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 10.1　Bonferroni 校正下，个体效能下降而析取效能可能上升</p>
    <p class="viz-sub">左图按 10.A.1 的公式重算个体效能随检验数 n 的变化；右图按 10.A.2 的潜变量模型重算析取效能随相关系数 rho 的变化。数据按书中公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="bp-n">检验数 n <output id="bp-n-out">6</output></label>
        <input type="range" id="bp-n" min="1" max="40" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="bp-rho">结局间相关系数 rho <output id="bp-rho-out">0.30</output></label>
        <input type="range" id="bp-rho" min="0" max="0.95" step="0.01" value="0.30">
      </div>
    </div>
    <div id="fig-bonf"></div>
    <div id="fig-disj"></div>
    <div class="viz-readout prose" id="read-bonf"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>个体效能</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>析取效能 k = 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>析取效能 k = 5</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>析取效能 k = 10</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>不校正的 80%</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostA = document.getElementById("fig-bonf");
    var hostB = document.getElementById("fig-disj");
    var read = document.getElementById("read-bonf");
    var nEl = document.getElementById("bp-n");
    var rEl = document.getElementById("bp-rho");
    var nOut = document.getElementById("bp-n-out");
    var rOut = document.getElementById("bp-rho-out");
    if (!hostA || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var n = +nEl.value, rho = +rEl.value;
      nOut.textContent = n;
      rOut.textContent = rho.toFixed(2);

      var pts = S.bonferroniPowerCurve(40);
      var line = pts.map(function (p) { return [p.n, p.power]; });

      var ca = new S.Chart(hostA, {
        height: 260, xLabel: "检验数 n", yLabel: "个体效能",
        xDomain: [1, 40], yDomain: [0, 1], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      ca.setScales([1, 40], [0, 1]).axes();
      ca.hline(0.8, { color: "var(--ink-3)", dash: "4 4", label: "80%" });
      ca.line(line, { color: "var(--series-1)", width: 2.5 });
      var pw = S.bonferroniPower(n);
      ca.dots([[n, pw]], { color: "var(--series-1)", r: 5 });
      ca.vline(n, { color: "var(--ink-3)", dash: "3 3" });

      var ks = [2, 5, 10];
      var colors = ["var(--series-2)", "var(--series-3)", "var(--series-4)"];
      var cb = new S.Chart(hostB, {
        height: 260, xLabel: "结局间的相关系数 rho", yLabel: "析取效能",
        xDomain: [0.02, 0.97], yDomain: [0.6, 1.0], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      cb.setScales([0.02, 0.97], [0.6, 1.0]).axes();
      cb.hline(0.8, { color: "var(--ink-3)", dash: "4 4" });
      for (var i = 0; i < ks.length; i++) {
        var curve = S.disjunctiveCurve(ks[i], 0.025, 60).map(function (p) { return [p.rho, p.power]; });
        cb.line(curve, { color: colors[i], width: 2, dash: i === 0 ? null : (i === 1 ? "6 3" : "2 3") });
        cb.dots([[rho, S.disjunctivePower(ks[i], rho)]], { color: colors[i], r: 4 });
      }
      cb.vline(rho, { color: "var(--ink-3)", dash: "3 3" });
      cb.label(0.06, 0.615, "k = 2（实线）/ 5（长虚线）/ 10（点线）", { color: "var(--ink-3)", dy: 0 });

      var d2 = S.disjunctivePower(2, rho), d5 = S.disjunctivePower(5, rho), d10 = S.disjunctivePower(10, rho);
      var msg = "n = <b>" + n + "</b> 时个体效能被压到 <b>" + (100 * pw).toFixed(1) + "%</b>。";
      msg += "<br>rho = <b>" + rho.toFixed(2) + "</b> 时析取效能：k = 2 → <b>" +
        d2.toFixed(3) + "</b>，k = 5 → <b>" + d5.toFixed(3) + "</b>，k = 10 → <b>" + d10.toFixed(3) + "</b>。";
      if (d10 > 0.8) msg += "<br>检验数增加<b>提高</b>了「至少有一个显著」的概率——这就是 Bonferroni 批评第一条的反面。";
      else msg += "<br>相关太强，检验数增加反而<b>降低</b>了析取效能：所有检验一起显著或一起不显著。";
      read.innerHTML = msg;
    }

    nEl.addEventListener("input", draw);
    rEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **左图单调下降**：$n$ 从 1 到 40，个体效能从 0.80 掉到 0.34。这是 Bonferroni 批评第一条的算术。
2. **右图不单调**：$\rho$ 小的时候，$k=10$ 的析取效能接近 1（0.99）；$\rho$ 大的时候跌到 0.69，**比不校正的单次检验还低**。
3. **三条曲线各自在 $\rho\approx0.75$–0.80$ 处穿过 0.80**（精确值：$k=2$ 在 0.797，$k=5$ 在 0.768，$k=10$ 在 0.747——$k$ 越大，穿越点越靠左）。这不是巧合：相关接近 1 时，$n$ 个检验等价于一个检验，而 Bonferroni 把每一个都按 $\alpha/n$ 检验，于是整体比单个检验还保守。

**这就把「Bonferroni 削弱效能」这句话拆成了两句**：削弱的是个体效能（永远成立）；析取效能取决于相关结构（可能升，可能降）。

#### 第二条批评

> 仍可能出现这样一种情形：相当多的检验在 $\alpha$ 水平显著，却没有一个在 $\alpha/n$ 水平显著。于是我们可能在形式上无法宣布治疗显著，尽管内心强烈相信情况确实如此。

Senn 在这里插了一句很锋利的话：**这说明实践中我们未必是逐项查看结果就对疗效下结论的。** 也就是说，人们其实一直在做「整体的判断」，只是没有把它写成检验。

#### 第三条批评

> Bonferroni 校正相当悲观，并且在临床结局呈正相关——通常也应如此预期——的情形下偏于保守。

`code/chapter-10.R` 第 6 节把「保守」量化了。$n=5$、目标 FWER = 0.05、结局等相关：

```text
  n = 5，目标 FWER = 0.05
  rho      Bonferroni 实际   Šidák 实际      精确（等相关的真值）
  0.00     0.0490            0.0500          0.0500
  0.20     0.0479            0.0489          0.0500
  0.50     0.0421            0.0429          0.0500
  0.80     0.0298            0.0303          0.0500
  0.95     0.0189            0.0193          0.0500
```

**$\rho=0.95$ 时，Bonferroni 名义上控制 5%，实际只用了 1.9%。** 多出来的 3.1 个百分点全是白送的。Šidák 稍好，但在强相关下同样远低于 0.05。

**教学补充**：这个表还揭示了一件事——**「保守」不是 Bonferroni 的缺陷，而是它的设计。** 它不利用任何相关信息，所以对任何相关结构都安全；代价就是在相关强的时候浪费。要用上相关信息，就得换方法（10.2.5 的多元检验、10.2.11 的闭合检验、10.2.14 的 FDR）。

#### Holm：改进，但没解决

Holm（1979）的逐步下降程序：把 $P$ 值从小到大排序 $P_{(1)}\le\cdots\le P_{(m)}$，依次比较 $P_{(i)}$ 与 $\alpha/(m-i+1)$，一旦某个不显著就停。

`code/chapter-10.R` 第 7 节的模拟（$m=5$，1 个真零假设、4 个真实效应，$B=20000$）：

```text
  delta   FWER(B)  FWER(H)  全检出(B)  全检出(H)
  0.0     0.0103   0.0103    0.0000     0.0000
  2.0     0.0103   0.0103    0.0059     0.0232
  2.5     0.0103   0.0103    0.0487     0.1283
  3.0     0.0103   0.0103    0.1960     0.3581
  3.5     0.0103   0.0103    0.4572     0.6430
```

**FWER 完全相同，但「四个真效应是否全部检出」差得很远**：$\delta=3$ 时 Holm 是 0.358，Bonferroni 只有 0.196。

Senn 的评语是：**「但它们并未完全摆脱上述批评。」** 对——Holm 改善的是个体效能，前三条批评里的第一条仍在，第二、三条也仍在。

### 10.2.5 「该问题可使用整体多元检验来解决」

**主张**：构造一个**同时**检验「多个结局在两种治疗下相同」的程序，比如 Hotelling 的 $T^2$。这类检验能利用观测值的**经验相关结构**，正好回应 Bonferroni 的第三条批评。

**两条困难**：

**第一，它完全不用任何关于治疗可能效应的知识。** Senn 的算例：哮喘试验比较试验药与标准支气管扩张剂，测 FEV₁、FVC、RAW、PEF。$T^2$ 容许的备择假设不只是两个「一致」的情形（四项全好、或四项全差），还包括：

| 模式 | 个数 |
|---|---|
| 四项全好 / 四项全差 | 2 |
| 任意两项好、两项差 | 6 |
| 任意三项好、一项差 | 4 |
| 任意三项差、一项好 | 4 |
| **合计混合备择** | **14** |

**效能就在这 14 个混合备择上被耗散**，而这些假设先验上极不可能。于是整个程序对真正关心的假设**效能很低**。

**第二，所提的问题本身几乎没有意思。** 即便原假设被拒绝，结论也不含多少信息。Senn 的比喻：

> 这好比民意调查员在街上拦住一个人，列出政府的数项政策问道：「这些政策您是否反对其中任何一项？」——回答「是」并没有提供多少信息。

（这一节里还夹了一句全书最刻薄的旁白：**「多元分析：在你不知道问题是什么时寻找答案的一种方式。」**）

### 10.2.6 「该问题可通过整体单变量检验来处理」

**主张**：与其任意合并（10.2.3），不如构造一个**单一的单变量检验**。O'Brien（1984）的程序：就每个结局对每位患者排秩，把秩求和，再比较各治疗组的总和。

**批评**：这种做法对两个结局**等权**，而等权同样是任意的。多数医师会同意两项测量中一项远比另一项重要。

**更狠的一击是「权重对测量选择不具不变性」**。Senn 的哮喘例子：

- PEF 是**流量**测量，FEV₁ 是**容量**测量，两者测的东西颇不相同；
- 但 FVC 与 FEV₁ 非常相似（都是容量）。

所以把 FEV₁、FVC、PEF 放进同一分析，虽然每项测量名义上等权，**容量实际得到的权重是流量的两倍**。

**教学补充**：这是一个「重复计数」问题，而不是「加权」问题。三个测量里有两个高度冗余，等权求和就等于给那个冗余的维度加倍权重。要处理它，必须**显式**考虑相关结构——Cornelli & Klersy（1996）、O'Brien（1984）、Pocock 等（1987）、Senn（1989）都提过方案。

### 10.2.7 「存在随时间重复测量时，该问题可通过建模来处理」

**主张**：用随机斜率模型（Laird & Ware 1982）。第 8 章已经讨论过重复测量建模，并指出：**这一做法并不总是稳健，可能导致（隐含的）古怪的治疗效应度量。**

Senn 的态度是「可以用，但要知道代价」：模型正确时非常高效，毫无疑问会继续流行。

**然后他转向一个他明确说「极不恰当」的做法**：对重复测量套用**裂区方差分析**。

为什么错？因为测量结构（个体内的各时点）与「可在小区内随机化处理」的设计之间存在一种**误导性的相似**。但：

> 时间不能被随机化，且时间本来就是次序居于根本地位的东西：在重复测量设计中改变测量次序**本应**改变结果，若结果不变，分析必定是错的。因此，这一类比是虚假的。

**这句话值得逐字读**。裂区设计的前提是「小区内的处理可以随机分配」；时间的顺序**不能**随机分配（你不可能让患者先吃第 8 周的药再吃第 1 周的药），而且顺序本身就是效应的一部分（携带效应、练习效应、耐受）。所以「个体 = 整区、时点 = 裂区」这个映射在**可交换性**上就断了。

批评见 Finney（1990）、Yates（1982），进一步讨论见 Senn 等（2000）。

### 10.2.8 「预先指定的结局上得到显著结果，即允许对次要终点进一步作有效的分析」

**主张**：只要**某一项**预先指定的分析显著——无论是 10.2.5/10.2.6 那样的整体分析、单一终点分析，还是 10.2.4 那样经过调整保护的一组终点——每次试验至少犯一个 Ⅰ 类错误的概率就已经被控制了。既然这个重要保证已经给出，进一步的探索性分析就是允许的。

这就是**门控**（gate-keeper）：主要分析是进入条件，只有满足它的试验才获准继续做次要分析。

**Senn 抓住的是论文标题的空白**：

> 然而，题目并不是《主要终点若显示了明确的统计学显著性，次要终点便可有效分析》，而 O'Neill 也并未主张后者总是可以接受的。

（O'Neill 1997 的标题是「主要终点若未显示明确的统计学显著性，次要终点便无法有效分析」。**「A 蕴含 B」不等于「非 A 蕴含非 B」。**）

**两端的批评**：

- **不认为需要校正的人**会说：无论做多少次检验，对真原假设而言显著结果的**期望比例**并不会增大。唯一的问题是不肯好坏兼收、只盯着显著的。
- **相信强控制的人**会说：可以指定一个几乎注定显著的「**稻草人**」终点，然后自认为有权看任何东西。骨质疏松试验就是标准例子：要紧的是骨折率，但可以把弱得多的**骨密度**立为主要终点，再把一大堆骨折测量（总体、椎骨、手腕、髋部……）列为次要终点，只要其中一项显著就宣称疗效已获证实。

### 10.2.9 「比较多种治疗时，应先做一项比较所有治疗的整体检验」

**主张**：先做方差分析的 $F$ 检验，拒绝了再去做两两比较。逻辑是：先回答「至少有一种治疗与其余不同吗」，判「是」之后才有理由去找差异在哪。

**技术性的反驳**（Bauer 1991）：这控制住了**整体水平 $\alpha$**（global level），但**当治疗多于三个时，它并未控制多重性水平 $\alpha$**。

Senn 的例子：三个剂量的新制剂 + 一种标准药 + 一种安慰剂。我们**可能早就知道**标准药优于安慰剂。既然如此，一项灵敏度还过得去的试验，其「五种治疗全都相等」的整体检验**本来就该被拒绝**——不管三个剂量有没有效。所以这个整体检验什么也没证明。

> 倘若我们没有把安慰剂纳入进来，那么在进行两两比较之前，我们就得先做一项整体检验，把三个剂量彼此之间以及与一种对照药相比较。因此，纳入一个像安慰剂这样的「稻草人」治疗，并不能成为跳过这一额外步骤的理由。

**推论**：或许需要**一连串层层递进的检验**，自整体检验始——这正是 10.2.11 闭合程序的动机。

Senn 在这里加了一句罕见的个人经验：

> 在药物开发的多年经验里，我从未觉得这类整体显著性检验有什么意思，很快就再也不看它们了。（不过，有些统计学家并不同意这种态度。）

### 10.2.10 「即便至少犯一个 Ⅰ 类错误的概率得到了控制，条件错误率却未必如此」

这一节是全章技术上最漂亮的一段。

**设定**：安慰剂对照试验，$n$ 个剂量 $D_1,\dots,D_n$。每个剂量与安慰剂比，**剂量之间不比**。Bonferroni 把 $\alpha$ 除以 $n$，每个检验在 $\alpha/n$ 水平进行。作为控制 FWER 的手段，这个程序是**保守的**——没问题。

**现在假设**：最低剂量对安慰剂的对比 $D_1-P$ 显著了。人自然会指望其余对比也显著——最低剂量既然有效，最高剂量大约也有效。

**但还有另一个不那么中听的理由。** 假设最低剂量其实**毫无用处**，第一个对比之所以显著，只是因为**安慰剂的结果碰巧偏低**。而安慰剂的结果会参与**所有其他对比**的计算。于是即使所有剂量都无用，任一后续对比显著的机会也会**超过 $\alpha/n$，甚至超过 $\alpha$**。

> 事实上，与安慰剂相比显著的剂量越多，安慰剂的结果反常的可能性就越大。

**这就是条件错误率**：不是「单个检验犯错的概率」，而是「**在前面几个都显著之后**，下一个还犯错的概率」。FWER 控制的是前者，管不住后者。

#### 交互演示：条件错误率

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 10.2　每个对比都在 0.01 水平检验，但条件显著率一路爬到 0.47</p>
    <p class="viz-sub">按 10.A.3 的式 (10.A.3)–(10.A.6) 重算。拖动滑块改变每个对比的边际显著水平，看条件错误率怎么变。数据按书中公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ce-a">单个对比的双侧显著水平 <output id="ce-a-out">0.010</output></label>
        <input type="range" id="ce-a" min="0.002" max="0.05" step="0.001" value="0.010">
      </div>
      <div class="ctl">
        <label for="ce-n">已检验的对比数 <output id="ce-n-out">5</output></label>
        <input type="range" id="ce-n" min="1" max="10" step="1" value="5">
      </div>
    </div>
    <div id="fig-cond"></div>
    <div class="viz-readout prose" id="read-cond"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>条件显著率 xi(n)</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>边际水平 alpha/n 的起点</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>0.05 参考线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-cond");
    var read = document.getElementById("read-cond");
    var aEl = document.getElementById("ce-a");
    var nEl = document.getElementById("ce-n");
    var aOut = document.getElementById("ce-a-out");
    var nOut = document.getElementById("ce-n-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var alpha = +aEl.value, nmax = +nEl.value;
      aOut.textContent = alpha.toFixed(3);
      nOut.textContent = nmax;

      var zc = S.qnorm(1 - alpha / 2);
      var pts = S.conditionalErrorCurve(nmax, zc);
      var line = pts.map(function (p) { return [p.n, p.rate]; });

      var c = new S.Chart(host, {
        height: 300, xLabel: "对比序号 n（已检验 n 个，看第 n 个的条件显著率）",
        yLabel: "条件显著率",
        xDomain: [1, Math.max(5, nmax)], yDomain: [0, 0.6], xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c.setScales([1, Math.max(5, nmax)], [0, 0.6]).axes();
      c.hline(alpha, { color: "var(--ink-3)", dash: "4 4", label: "边际水平 " + alpha.toFixed(3) });
      c.hline(0.05, { color: "var(--series-3)", dash: "2 3", label: "0.05" });
      c.line(line, { color: "var(--series-1)", width: 2.5 });
      c.dots(line, { color: "var(--series-1)", r: 4 });

      var last = pts[pts.length - 1];
      var msg = "每个对比双侧 <b>" + alpha.toFixed(3) + "</b>，第一个对比的显著率就是 " +
        (100 * alpha).toFixed(1) + "%。";
      msg += "<br>第 <b>" + last.n + "</b> 个对比的条件显著率 = <b>" + last.rate.toFixed(4) + "</b>，" +
        "是边际水平的 <b>" + (last.rate / alpha).toFixed(1) + " 倍</b>。";
      if (last.rate > 0.05) msg += "<br>已经越过 0.05 —— 在「前面全显著」这个条件下，这个检验远不是 5% 的检验。";
      read.innerHTML = msg;
    }

    aEl.addEventListener("input", draw);
    nEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **第一个点总是等于边际水平**（0.01），因为没有任何条件。
2. **第二个点立刻跳到约 0.10**——书上的图 10.3 说的就是「第二个结果的条件概率已经超过 0.05」。
3. **曲线随对比数持续上升**，第五个到 0.47，接近书上的「近 50%」。

`code/chapter-10.R` 第 5 节的复算：

```text
  zc = qnorm(0.995) = 2.5758（单个对比双侧 0.01）
  第一个对比的边际显著率 phi(1) = 0.0100
  对比序号 n   条件显著率 xi(n)   书上图 10.3
  1            0.0100             0.010
  2            0.0993             0.100
  3            0.2433             0.245
  4            0.3687             0.380
  5            0.4664             0.495
```

**前三点与书上吻合到小数点后三位**；第四、五点复算比图上读出的值低 0.01–0.03。定性结论不受影响：**第一个对比被钉在 0.01，第五个已经接近 50%。**

**同一件事也发生在相关结局上。** 如果在 5% 水平上看到 FEV₁ 有显著差异，那么 PEF 出现显著差异的概率远高于 5%——不仅因为差异可能表明真有疗效，还因为**即便该差异出于虚假，测量值彼此相关这一事实也说明，再来一个虚假差异的可能性更大**。

### 10.2.11 「结构化的检验安排可以应对这一问题」

**主张**：与其对每个对比一视同仁，不如给备择假设**定一个结构**。回到 $n$ 个剂量的例子：也许我不肯接受任何剂量优于安慰剂，**除非所有更高剂量都优于安慰剂**。那我就可以这样操作：

1. 先检验最高剂量 $D_n$ 对安慰剂；
2. 唯有这一对比显著，才进而检验 $D_{n-1}$；
3. 依次下降。

**这个程序允许每个对比都在 $\alpha$ 水平检验，同时把 FWER 保持在 $\alpha$**——不论各假设孰真孰假。这就是「**序贯拒绝**」的思想：只有当前面（更高剂量）都拒绝了，后面才有机会被检验；而一旦某个没拒绝，链条就断了。

同类程序还有 Dunnett（多个治疗对一个对照）、Newman–Keuls、Duncan 等。

**困难有两层**：

- **实施上的**：要为备择假设定下合适的结构，以及与之配套的策略。
- **解释上的**：这类程序本质上是一条**行动规则**。问题在于，奉行这类规则的科学家究竟是否相信（并据以行事）这些规则，尤其**能否说服别人也如此**。当检验结成一张复杂的网时，这一点尤其成问题。

Senn 在这里点了一个更深的弱点：

> 频率学派与贝叶斯理论都有一个弱点：它们暗中处理的都只是**单个**的决策者（或至少是单个的推断者）。

#### 闭合检验程序

Marcus、Peritz 与 Gabriel（1976）的策略在 Neyman–Pearson 学派的理论统计学家中极受欢迎。

**定义**：考虑一组**对交集闭合**的假设。即：若 $H_{0a}$ 与 $H_{0b}$ 是两条原假设，我们也必须承认 $H_{0a}\cap H_{0b}$ 是一条假设，依此类推。

**拒绝规则**：一条假设可以被拒绝，当且仅当**它本身以及所有由它与别条假设相交而成的更高层假设**都在 $\alpha$ 水平被拒绝。

**三个均值的例子**（Bauer 1991）。设要检验三个均值都等于零，闭合集合是：

| 层级 | 假设 |
|---|---|
| 全局原假设 | $H_{111}:\mu_1=\mu_2=\mu_3=0$ |
| 交集原假设 | $H_{110}:\mu_1=\mu_2=0$，$H_{101}:\mu_1=\mu_3=0$，$H_{011}:\mu_2=\mu_3=0$ |
| 各个单个原假设 | $H_{100}:\mu_1=0$，$H_{010}:\mu_2=0$，$H_{001}:\mu_3=0$ |

要断定 $H_{100}$ 为假，必须**同时**在 $\alpha$ 水平拒绝：

- 单个假设 $H_{100}$；
- 两条交集假设 $H_{110}=H_{100}\cap H_{010}$ 与 $H_{101}=H_{100}\cap H_{001}$；
- 全局假设 $H_{111}=H_{110}\cap H_{101}$。

**通常按逐步下降（step-down）施行**：先做全局检验；拒绝了，下一层的全部交集检验接着做；这一层被拒绝的那些决定了级联还能往下走多远；最后才对各个单个假设逐一检验。

**两个性质**：

| 性质 | 含义 | 是否保证 |
|---|---|---|
| **相干性**（coherence） | 除非某条假设所属的更高层假设也被拒绝，否则不得断定这条被拒绝 | **按定义保证** |
| **相容性**（consonance） | 若全局被拒绝，则至少有一个单个假设被拒绝 | **不保证** |

Senn 的原话：

> 我们可能只拒绝了全局假设而不拒绝其他任何假设，于是落得一个结论：**有些假设是假的，却不知是哪些。**

#### 交互演示：相干但不一定相容

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 10.3　闭合检验：全局拒绝了，单个却一个都宣布不了</p>
    <p class="viz-sub">三个假设，交集检验用 chi-square（sum z^2 ~ chi2(|S|)）。拖动三个 z 值看拒绝集合怎么变。数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ct-z1">z1 <output id="ct-z1-out">1.80</output></label>
        <input type="range" id="ct-z1" min="-3" max="4" step="0.05" value="1.8">
      </div>
      <div class="ctl">
        <label for="ct-z2">z2 <output id="ct-z2-out">1.80</output></label>
        <input type="range" id="ct-z2" min="-3" max="4" step="0.05" value="1.8">
      </div>
      <div class="ctl">
        <label for="ct-z3">z3 <output id="ct-z3-out">1.80</output></label>
        <input type="range" id="ct-z3" min="-3" max="4" step="0.05" value="1.8">
      </div>
    </div>
    <div id="fig-closed"></div>
    <div class="viz-readout prose" id="read-closed"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>拒绝（P &lt; 0.05）</span>
      <span class="item"><span class="swatch" style="background:var(--surface-3)"></span>不拒绝</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-closed");
    var read = document.getElementById("read-closed");
    var els = ["ct-z1", "ct-z2", "ct-z3"].map(function (id) { return document.getElementById(id); });
    var outs = ["ct-z1-out", "ct-z2-out", "ct-z3-out"].map(function (id) { return document.getElementById(id); });
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var z = els.map(function (e) { return +e.value; });
      for (var i = 0; i < 3; i++) outs[i].textContent = z[i].toFixed(2);

      var res = S.closedTest(z, 0.05);
      var sets = res.subsets.slice().sort(function (a, b) { return b.S.length - a.S.length || a.mask - b.mask; });

      var rows = sets.map(function (s) {
        return {
          label: "H" + [0,1,2].map(function (i) { return s.S.indexOf(i) >= 0 ? "1" : "0"; }).join(""),
          p: s.p, rej: s.rejected, size: s.S.length,
        };
      });

      host.innerHTML = "";
      var wrap = document.createElement("div");
      wrap.style.display = "grid";
      wrap.style.gridTemplateColumns = "repeat(7, 1fr)";
      wrap.style.gap = "6px";
      wrap.style.margin = "8px 0";
      rows.forEach(function (r) {
        var cell = document.createElement("div");
        cell.style.padding = "8px 4px";
        cell.style.borderRadius = "6px";
        cell.style.textAlign = "center";
        cell.style.fontSize = ".8rem";
        cell.style.background = r.rej ? "var(--accent-soft)" : "var(--surface-3)";
        cell.style.border = r.rej ? "1px solid var(--accent)" : "1px solid var(--line)";
        cell.innerHTML = "<div style='font-weight:600'>" + r.label + "</div>" +
          "<div style='font-variant-numeric:tabular-nums'>P=" + r.p.toFixed(3) + "</div>" +
          "<div style='color:var(--ink-3)'>" + (r.rej ? "拒绝" : "不拒绝") + "</div>";
        wrap.appendChild(cell);
      });
      host.appendChild(wrap);

      var elemNames = ["H100", "H010", "H001"];
      var announced = [];
      for (var i = 0; i < 3; i++) if (res.elem[i]) announced.push(elemNames[i]);
      var msg = "全局 H111 的 P = <b>" + res.subsets[res.subsets.length - 1].p.toFixed(4) + "</b>，" +
        (res.globalRejected ? "<b>被拒绝</b>" : "未被拒绝") + "。";
      msg += "<br>可以宣布的单个假设：" + (announced.length ? "<b>" + announced.join("、") + "</b>" : "<b>一个也没有</b>") + "。";
      if (res.globalRejected && announced.length === 0) {
        msg += "<br><b>这就是不相容</b>：结论是「有些假设为假」，但说不出是哪些。";
      } else if (!res.globalRejected) {
        msg += "<br>全局没拒绝，相干性不允许宣布任何单个假设——哪怕某个 z 单独看很显著。";
      } else {
        msg += "<br>这次相容：全局拒绝，且有单个假设满足全部上层条件。";
      }
      read.innerHTML = msg;
    }

    els.forEach(function (e) { e.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这个演示最值得试的三个位置**：

1. **$z=(1.8,1.8,1.8)$**：全局 $\chi^2_3=9.72$，$P=0.021$，拒绝；但每个单假设 $P=0.072$，一个都宣布不了。**这就是不相容。**
2. **$z=(2.5,0.3,0.3)$**：$H_{100}$ 单独 $P=0.012<0.05$，但全局 $\chi^2_3=6.43$，$P=0.093$，不拒绝。**闭合程序比「直接看单个 P」更严**——相干性不许跳过上层。
3. **$z=(2.5,1.5,0.3)$**：全局 $P=0.035$，拒绝；$H_{100}$ 的上层全部拒绝，于是**可以宣布 $H_{100}$**。

`code/chapter-10.R` 第 8 节还模拟了不相容率：

```text
  模拟（B = 20000，chi-square 交集检验，alpha = 0.05）：
    theta = (0.0,0.0,0.0)：FWER = 0.0391，全局拒绝率 = 0.0495，其中不相容 = 0.2103
    theta = (0.5,0.5,0.5)：FWER = 0.0000，全局拒绝率 = 0.0983，其中不相容 = 0.2015
    theta = (1.5,1.5,0.0)：FWER = 0.0295，全局拒绝率 = 0.3938，其中不相容 = 0.1295
    theta = (2.0,0.0,0.0)：FWER = 0.0406，全局拒绝率 = 0.3557，其中不相容 = 0.0893
```

**全局零假设下 FWER 被控制在 0.05 以下（0.039，偏保守）；但全局被拒绝时，有 9%–21% 的情形是「不知哪一个」。**

**闭合程序的诱人之处**在于它提供了一种**自动而自洽**的途径来控制 Ⅰ 类错误率。**但它有三个未解决的问题**：

1. **检验统计量怎么定**：多个治疗组用一串 $F$ 检验是常见的；多个结局因为相关结构未知，找出既有效又实用的检验更难。
2. **自动套用会损失效能**：若不按关切程度给假设排序，回答最重要的问题时效能会损失。排序可以纳入，但程序就损失一些一般性（比如监管方不赞成申办方所定的排序）。
3. **前提本身可疑**：程序预设「我们希望控制至少犯一个 Ⅰ 类错误的概率」——这凭直觉看着在理，**逻辑上却难以辩护**。

### 10.2.12 「贝叶斯统计学能给出答案」

**主张**：为所有感兴趣的变量指定一个多元先验，用多元似然更新，形成多元后验。理想情形是嵌入随机效应模型，使人能针对任何新患者、利用其多元数据预测任何多元预后。若还愿意承认决策因人而异，再结合患者个人的效用函数（关于多元结局的）得出最优策略。

**Senn 的评语，全书最短的一节**：

> 这一方案唯一的缺陷是：**它无法实施。**

然后他补了一段元评论——这句话正是本书**第一版**里这一章的结尾：

> 我如今仍然相信这话不假：对这一问题，一个完全贝叶斯的方案是无法实施的。然而，这并不是不去考虑实践中所能为之事的理由。

（这一节里还有一句：**「贝叶斯统计学：一种为『如何找到答案』找到答案的手段，可惜很少能给出答案本身。」**）

### 10.2.13 「贝叶斯的选择悖论」

Dawid（1994）提出过一个悖论。Senn 用了一个**他自己承认很不真实**的例子：

> 设想我们从一项多治疗试验的若干治疗中挑出了一项：该试验对 $k$ 种治疗各研究了 $n$ 例患者，而我们想用观测到的均值，就「真实」的总体平均结局作一番贝叶斯陈述。问题是：**若所选的治疗正是因为它观测均值最高才被选中，我们的推断会不会因此有所不同？**

**两处不真实**（Senn 自己指出）：其一，除非两种试验治疗是同一治疗的不同剂量，我们不会把两种试验治疗放进同一试验；其二，出于第 3 章的理由，我们关心的通常是对照性比较，而不是总体均值。

**简化**：个体反应方差已知且对各治疗相同。设治疗 $i$ 的样本均值 $\bar X_i\sim N(\mu_i,\sigma^2/n)$。

**结论**：若对治疗均值使用共轭正态先验 $N(\mu,\gamma^2)$，那么所推断的那一项治疗**究竟是随机选出的，还是因为观测均值最大而被选出的，全然没有分别**。贝叶斯推断只需要**该治疗的数据与先验**。

**为什么？** Senn 的解释值得完整引：

> 对真实的总体均值设一个正态先验，再从该总体观测到一个样本，这在形式上与下面这件事类似：人已经观测了**无穷多个**总体均值（正是它们构成了先验）；从这无穷多个总体中随机抽出一个总体（却不知抽到的是哪一个），从中观测到一个样本，现在进而对均值作推断。于是暗地里，人是在拿样本均值同无穷多个已知的总体均值作比较。这样，再拿它与本地观测到的某些样本均值相比，就添不上什么有用的新信息；因而样本均值在这组样本中是否最大，也就同样无足轻重了。

**教学补充：这个「无关」不是免费的。** `code/chapter-10.R` 第 10 节把这句话跑成了数字。设 $k=10$ 个治疗、每组 $n=20$、$\sigma^2=1$，选观测均值最大的那个，$B=20000$ 次：

```text
  先验方差   选择偏倚   正态先验覆盖率   平坦先验覆盖率
  1.00       0.0737     0.9482           0.9385
  0.25       0.1434     0.9465           0.9128
  0.05       0.2440     0.9472           0.8517
  0.01       0.3128     0.9492           0.8019
```

**正态先验的可信区间覆盖率始终是 95%**，哪怕选择偏倚从 0.07 涨到 0.31。原因是：给定 $\bar X$ 的后验是精确的，而选择**只通过 $\bar X$** 起作用。

**平坦先验（$\bar X\pm1.96\,\mathrm{SE}$）的覆盖率则随偏倚增大而崩塌**：先验方差 1 时还有 0.94，先验方差 0.01 时只剩 0.80。

**所以「贝叶斯不必校正」这句话要加一个从句**：不必校正，**因为先验已经替你校正了**。先验越紧，它替选择做的校正越多；而这部分信息**完全来自先验，不来自数据**。如果先验说「各治疗的均值散布在 0 附近、方差为 1」，那么观测到最大值 2.0 时，后验会把它拉回到 1.90——拉回来的那 0.10 就是先验付的钱。

**这就是悖论的两面**：贝叶斯「不必」校正，频率学派「必须」校正；两者都对，因为它们在回答不同的问题。

进一步讨论见 Senn（2008a, 2013）与第 19 章。

### 10.2.14 「控制错误发现率」

Senn 开门见山：**这一议题对药物发现（discovery）的意义大于对药物开发（development）的意义**，但近年来已经重要到必须纳入。

Benjamini & Hochberg（1995）那篇论文到 2020 年已获 **65 000 次引用**。他们提请注意的是**另一类错误率**。

#### 表 10.1：九个格子

| | 接受 | 拒绝 | 合计 |
|---|---|---|---|
| **真原假设** | $U$ | $V$ | $m_0$ |
| **假原假设** | $T$ | $S$ | $m-m_0$ |
| **合计** | $m-R$ | $R$ | $m$ |

$U,V,T,S$ 是**不可观测**的随机变量；$R$ **可观测**。也就是说：**我们能看到自己拒绝了多少条（$R$），但不知道有多少条是假的（$S$）。**

三种错误率：

$$
\mathrm{PCER}=E\!\left[\frac{V}{m}\right],\qquad
\mathrm{FWER}=P(V\ge1),\qquad
\mathrm{FDR}=Q_c=E\!\left[\frac{V}{V+S}\right]=E\!\left[\frac{V}{R}\right]
$$

**三者的差别一眼看清**：

- **PCER**：错误拒绝占**全部被检假设**的比例的期望。
- **FWER**：**至少**有一条被错误拒绝的概率。
- **FDR**：错误拒绝占**全部拒绝**的比例的期望。

**PCER 的算术**：若全部原假设为真（$m_0=m$，$S=0$），每个检验在 $\alpha$ 水平进行，则 $E[V/m]=\alpha$。若有一些假原假设，$V$ 的期望更小、$m$ 不变，于是 $E[V/m]<\alpha$。**所以按这个策略，PCER 自动被控制在 $\alpha$ 或以下。** 这其实就是 10.2.2 那个说法的正式版本。

**FWER 的算术**：要压到 $\alpha$ 以下，标准做法是每个检验在 $\alpha/m$ 水平进行（Bonferroni）。

**FDR 的算术**：介于两者之间。它允许一些假阳性，只要假阳性在**已发现**里占比不高。

#### 什么时候该控制 FDR

Benjamini & Hochberg 举了三个情形，Senn 逐一评价：

| 情形 | Senn 的评价 |
|---|---|
| 多个终点比较某治疗与对照，关心的是**整体轮廓** | 合理 |
| 考察**多个亚组**，愿意接受一些假阳性以换取找到真阳性 | 合理（呼应第 9 章） |
| **筛选各种化合物**寻找有开发潜力的药物 | **「在我看来，这第三种才是最重要的。」** |

**Senn 最看重第三条，理由很具体**：FDR 绕开了一个与**试验中治疗数目**有关的特殊困难。

> 设想有两位科学家同在一个实验室工作。两人各自在一项体外试验中把某一类（不同类的）化合物的成员与对照作比较。一位比较三种化合物，另一位比较六种。为什么比较六种的那一位，要为显著性作出比比较三种的那一位更大的调整？倘若那项涉及六种化合物的试验被拆成两项各含三种的试验来做，那么本来所作的调整也就相当了。对每位科学家来说，只控制错误发现率反倒显得更为自然。

**这个论证很值得记住**：Bonferroni 的校正量取决于「你把多少东西放进同一个试验」，而这**不是科学问题，是行政问题**。同一个实验室、同一批化合物，分成一个试验做还是两个试验做，科学上完全一样，Bonferroni 的阈值却变了。FDR 没有这个毛病，因为它控制的是「已发现里错的占比」，与 $m$ 的关系弱得多。

`code/chapter-10.R` 第 9 节的模拟（$m=100$，$m_0=80$，假零假设效应量 $\mu=3$，$B=2000$）：

```text
  方法          E[V]     E[R]     FDR      FWER
  Bonferroni    0.04     6.38     0.0070   0.0440
  BH            0.56     12.77     0.0436   0.4095
```

**读法**：Bonferroni 平均只检出 6.4 个真效应，几乎不出错（FDR 0.007），FWER 0.044 达标。BH 平均检出 12.8 个——**两倍**——FDR 0.044 控制在 0.05 附近，但 FWER 高达 0.41。

**两者没有谁更好，只有「你想控制什么」**：保证「一个都不错」，还是保证「错的占已发现的 5% 以内」。

#### 交互演示：Bonferroni 与 BH 的取舍

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 10.4　同样的 100 个检验，Bonferroni 与 BH 各自检出多少、错多少</p>
    <p class="viz-sub">浏览器内实时模拟（每次 800 次重复，固定种子）。拖动滑块改变真零假设的比例与效应量。数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="fd-m0">真零假设比例 m0/m <output id="fd-m0-out">0.80</output></label>
        <input type="range" id="fd-m0" min="0.1" max="0.95" step="0.05" value="0.8">
      </div>
      <div class="ctl">
        <label for="fd-mu">真效应的标准化大小 <output id="fd-mu-out">3.0</output></label>
        <input type="range" id="fd-mu" min="1.5" max="4.5" step="0.1" value="3">
      </div>
    </div>
    <div id="fig-fdr"></div>
    <div class="viz-readout prose" id="read-fdr"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Bonferroni</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Benjamini-Hochberg</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>真效应个数</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-fdr");
    var read = document.getElementById("read-fdr");
    var m0El = document.getElementById("fd-m0");
    var muEl = document.getElementById("fd-mu");
    var m0Out = document.getElementById("fd-m0-out");
    var muOut = document.getElementById("fd-mu-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    var M = 100, B = 800, alpha = 0.05;

    function draw() {
      var frac = +m0El.value, mu = +muEl.value;
      m0Out.textContent = frac.toFixed(2);
      muOut.textContent = mu.toFixed(1);
      var m0 = Math.round(M * frac);

      var rng = S.mulberry32(20261021);
      var vb = 0, rb = 0, vh = 0, rh = 0, fwb = 0, fwh = 0;
      for (var b = 0; b < B; b++) {
        var p = new Array(M);
        for (var i = 0; i < M; i++) {
          var z = S.rnorm(rng) + (i < m0 ? 0 : mu);
          p[i] = 2 * (1 - S.pnorm(Math.abs(z)));
        }
        var rbArr = p.map(function (v) { return v <= alpha / M; });
        var rhArr = S.bhReject(p, alpha);
        var nb = 0, nh = 0, eb = 0, eh = 0;
        for (var j = 0; j < M; j++) {
          if (rbArr[j]) { nb++; if (j < m0) eb++; }
          if (rhArr[j]) { nh++; if (j < m0) eh++; }
        }
        vb += eb; rb += nb; vh += eh; rh += nh;
        if (eb > 0) fwb++;
        if (eh > 0) fwh++;
      }

      var c = new S.Chart(host, {
        height: 300, xLabel: "方法", yLabel: "平均检出的个数",
        xDomain: [0, 3], yDomain: [0, Math.max(M - m0, rb / B, rh / B) * 1.25 + 1],
        xTicks: 0, yTicks: 5,
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(0); },
      });
      c.setScales([0, 3], [0, Math.max(M - m0, rb / B, rh / B) * 1.25 + 1]).axes();
      var ymax = Math.max(M - m0, rb / B, rh / B) * 1.25 + 1;
      var bars = [
        { x: 0.35, h: rb / B, col: "var(--series-1)", lab: "Bonferroni" },
        { x: 1.15, h: rh / B, col: "var(--series-2)", lab: "BH" },
        { x: 1.95, h: M - m0, col: "var(--series-3)", lab: "真效应" },
      ];
      bars.forEach(function (bb) {
        c.rect(bb.x, 0, 0.55, bb.h, { color: bb.col, opacity: 0.55 });
        c.label(bb.x + 0.275, bb.h + ymax * 0.02, bb.h.toFixed(1),
          { color: "var(--ink-2)", anchor: "middle", dy: 0 });
        c.label(bb.x + 0.275, -ymax * 0.06, bb.lab,
          { color: "var(--ink-3)", anchor: "middle", dy: 0 });
      });

      var fdrB = vb / Math.max(rb, 1), fdrH = vh / Math.max(rh, 1);
      var msg = "真效应 <b>" + (M - m0) + "</b> 个，真零假设 <b>" + m0 + "</b> 个。";
      msg += "<br>Bonferroni：平均检出 <b>" + (rb / B).toFixed(1) + "</b>，其中假阳性 " +
        (vb / B).toFixed(2) + "，FDR = <b>" + fdrB.toFixed(3) + "</b>，FWER = <b>" + (fwb / B).toFixed(3) + "</b>。";
      msg += "<br>BH：平均检出 <b>" + (rh / B).toFixed(1) + "</b>，其中假阳性 " +
        (vh / B).toFixed(2) + "，FDR = <b>" + fdrH.toFixed(3) + "</b>，FWER = <b>" + (fwh / B).toFixed(3) + "</b>。";
      msg += "<br>BH 多检出 <b>" + ((rh - rb) / B).toFixed(1) + "</b> 个真效应，代价是 FWER 从 " +
        (fwb / B).toFixed(2) + " 升到 " + (fwh / B).toFixed(2) + "。";
      read.innerHTML = msg;
    }

    m0El.addEventListener("input", draw);
    muEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **把 `mu` 拉到 4.5**：真效应都很强，Bonferroni 和 BH 都接近「全检出」，差别消失。
2. **把 `mu` 拉回 1.5**：BH 明显多检出，代价是 FWER 升到 0.9 以上——几乎必然至少错一个。
3. **把 `m0/m` 拉到 0.95**（绝大多数是零假设）：Bonferroni 几乎什么都检不出，BH 开始出现较多假阳性。

**技术议题超出本书范围**（Senn 明说）。这里只记住一件事：**FDR 控制的不是「犯错的可能性」，而是「犯错的浓度」。**

### 10.2.15 「事后 ANOVA 式 t 检验或独立 t 检验」

这一节讨论一个容易和多重性混淆的问题：**只比较两个治疗时，方差应当从所有治疗合并估计，还是只对本次比较的两组作合并？**

- **前者**：用全部数据拟合线性模型、再考察某一特定两两对比时，自动发生。
- **后者**：使用 $t$ 检验时的做法。

**Senn 的结论分两层**：

**第一层：假设检验稳健，置信区间未必。** $t$ 检验在「各治疗相等」的原假设下通常稳健，**前提是用于比较的方差完全取自组内**。要使**置信区间**也稳健，可能还需要所比较两组的例数大致相等。理由：

> 在常规 $t$ 检验中，某一组对比较的总体真实方差的贡献，与该组受试者人数**成反比**；而它对方差合并估计的贡献，却与受试者人数**成正比**。于是，人数较少的那一组对真实方差更为重要，对其估计却不那么重要。

**第二层：原假设本身包含了方差相等。** 在「治疗之间无差异」这一原假设下，不仅均值要相等，**方差也必须相等**，所以至少在假设检验这一点上，合并全部组的方差不成问题。

**但一旦原假设不是「全部相等」，问题就来了**：

> 对两个治疗之间的差异作假设检验时，二者相等是被检验假设的一部分，**对数据集中的任何其他治疗却并非如此**。设想比较两种治疗高血压的方案，同时又设有安慰剂组。我们完全可以想象这样的情形：两个活性药组的方差高于安慰剂组。果真如此，把各组的方差合并起来，就会使两个活性治疗相互比较时的 **Ⅰ 类错误率膨胀**。

**协方差同理**：若 ANCOVA 的斜率只从所比较的两组估计，按 7.2.7 节的理由几乎无害；但把一项研究中所有组都合并起来估计，就没那么显而易见了。

**最后一段是本章少见的乐观转折**：

> 人不该总把多重性看成一桩祸事。它有时会给人提供对某些特征进行建模的机会。实际问题在于，多数试验并没有足够的组数把这样的模型成功地建起来。

例子：利用「许多治疗已在许多试验中被研究过」这一事实来**压缩方差估计**（在合并估计与完全独立估计之间取折中值），见 Senn 等（2019）。

### 10.2.16 「有多个终点时二分化可带来检验效能的提升」

这一节是全章最反直觉的。Senn 感谢 Peter Westfall 就此议题的讨论，并推荐他那篇「标题具挑衅性、内容也饶有趣味」的文章（Westfall 2011）。

**悖论在哪**：就**单一**结局而言，二分化素来被认为主意不佳。Westfall 自己也声明：

> 我并不主张更多地使用二分化，也不打算去驳斥反对它的许多有力论证；我只是指出一些能大幅提高多重比较程序检验效能的途径，而这种提高在二分化之后偶尔（且令人意外地）会发生。（p. 354）

**机制：离散检验的显著性水平可能根本达不到。**

Tarone（1990）早就指出过：若检验统计量是离散的，某些显著性水平可能**根本无从取得**。

**具体例子**：平行组试验，每组 10 人。准备分析 $k$ 个连续测量，每个都已化为「差」与「好」的二分。**揭盲之前**我们看到，其中某一测量上有 **4 个好结局、16 个差结局**。于是任何一张 $2\times2$ 表的边际合计都已知，剩下要弄清的只是干预组中的好结局数目 $x$。

| | 干预 | 对照 | 合计 |
|---|---|---|---|
| 好 | $x$ | $4-x$ | 4 |
| 差 | $10-x$ | $6+x$ | 16 |
| 合计 | 10 | 10 | 20 |

$x$ 必须是 0 与 4 之间的整数，**4 最能提示治疗效应**。

**五种可能的表**（表 10.3）：

| 干预组好结局数 $x$ | 概率 | 单侧 $P$ |
|---|---|---|
| 0 | 0.0433 | 1.0000 |
| 1 | 0.2477 | 0.9567 |
| 2 | 0.4180 | 0.7090 |
| 3 | 0.2477 | 0.2910 |
| 4 | 0.0433 | 0.0433 |

**最小可能的 $P$ 是 0.0433。** 但这是**单侧**的，须对照监管通行的**单侧 2.5%**。于是：

> 并不存在任何使揭盲后结果得以显著的情形。

**推论**：如果接受「应当以边际合计为条件」（这本身在统计学家之间就是一桩历时已久的争议），而且我们关心「显著性」，那就不妨把这特定一项分析**从正在考虑的分析清单中删去**。既然如此，**把它计入 Bonferroni 的分析数目并不恰当**。

#### 再进一步

假若换作边际 **5 好 15 差**，最小 $P$ 就不是 0.0433 而是 **0.0163**。由于共有 $k$ 个测量，若用 Bonferroni–Holm 程序，在 $k\ge2$ 时临界水平至多 $0.025/k\le0.0125$。**本检验的 $P$ 值必定大于此值。**

于是可以这样：

1. 把这一检验从 $k$ 个检验中**删去**；
2. 对余下的 $k-1$ 个施加 Bonferroni–Holm；
3. **倘若 $k-1$ 个全都显著**，再回头做删去的那个。

#### 交互演示：离散检验的「天花板」

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 10.5　边际合计决定了一个离散检验能达到的最小 P 值</p>
    <p class="viz-sub">每组 10 人，共 20 人。拖动滑块改变「好结局」的总数，看最小可达单侧 P 值怎么变。横轴是干预组的好结局数，纵轴是 -log10(P)（越高越显著）。数据按超几何分布计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="dt-g">好结局总数 g <output id="dt-g-out">4</output></label>
        <input type="range" id="dt-g" min="1" max="10" step="1" value="4">
      </div>
    </div>
    <div id="fig-disc"></div>
    <div class="viz-readout prose" id="read-disc"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>各 x 对应的单侧 P 值</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>单侧 2.5% 门槛</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-disc");
    var read = document.getElementById("read-disc");
    var gEl = document.getElementById("dt-g");
    var gOut = document.getElementById("dt-g-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var g = +gEl.value;
      gOut.textContent = g;

      var pts = S.table103(g, 20 - g, 10);
      var line = pts.map(function (p) {
        return [p.x, -Math.log10(Math.max(p.p, 1e-12))];
      });
      var pmin = S.minAttainableP(g, 20 - g, 10);
      var ymin = -Math.log10(pmin);

      var c = new S.Chart(host, {
        height: 300, xLabel: "干预组的好结局数 x", yLabel: "-log10(单侧 P)",
        xDomain: [0, 10], yDomain: [0, Math.max(ymin * 1.15, 2.2)], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      c.setScales([0, 10], [0, Math.max(ymin * 1.15, 2.2)]).axes();
      c.hline(-Math.log10(0.025), { color: "var(--series-3)", dash: "4 4", label: "单侧 2.5%" });
      c.line(line, { color: "var(--series-1)", width: 1.5, opacity: 0.45 });
      c.dots(line, { color: "var(--series-1)", r: 5.5 });
      c.vline(g, { color: "var(--ink-3)", dash: "3 3" });
      c.label(g + 0.2, ymin, "最小可达 P = " + pmin.toFixed(4),
        { color: "var(--ink-2)", anchor: "start", dy: -8 });

      var msg = "好结局总数 <b>" + g + "</b>，最小可达单侧 P = <b>" + pmin.toFixed(4) + "</b>。";
      if (pmin < 0.025) {
        msg += "<br>低于单侧 2.5% —— 这个检验<b>有可能</b>显著。";
      } else {
        msg += "<br>高于单侧 2.5% —— 揭盲后无论看到哪张表都<b>不可能</b>显著。";
        msg += "<br>这类检验可以从 Bonferroni 的计数里剔除，不必为它付校正的代价。";
      }
      if (g <= 4) msg += "<br>书上的表 10.3 就是 g = 4 的情形：最小 P = 0.0433。";
      read.innerHTML = msg;
    }

    gEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **$g=4$ 时曲线整个在 2.5% 门槛之下**（除 $x=4$ 那一点刚好 0.0433），所以不可能显著。
2. **$g=5$ 时最右点越过门槛**（0.0163 < 0.025），有可能显著。
3. **$g$ 越小，天花板越低**。$g=1$ 时最小 $P=0.5$，$g=2$ 时 0.237，$g=3$ 时 0.105——都远够不着。

`code/chapter-10.R` 第 1、2 节的完整复算：

```text
  干预组好结局数 x   概率      单侧 P（X >= x）
               0   0.0433    1.0000
               1   0.2477    0.9567
               2   0.4180    0.7090
               3   0.2477    0.2910
               4   0.0433    0.0433
  概率之和 = 1.0000（应为 1）
  最小可达 P = 0.0433（书上印 0.0433）
```

**逐格吻合。**

#### Westfall 的例子，以及「不做二分化会更好」

Westfall 把上面这个 10 对 10 的情形放进临床前背景：**1000 个候选基因**检查基因表达抑制。活性按 $\log_2$ 尺度度量，高值为差、零为无活性。999 个实例什么也没发生（期望 0），剩下那 1 个出现不良效应：对照组期望 1.25、治疗组期望 0.75。治疗带来的期望抑制量 $1.25-0.75=0.5$。组内方差都是 $0.25^2$。在 1 处二分化，用 Fisher 精确检验，单侧显著性水平取 0.05（不是 0.025）。

**关键数字**：均值 0、标准差 0.25 时，表达量 $\ge1$ 的概率是 **0.0000317**（阈值 1 距均值 4 个标准差）。20 个样本中出现 4 个这样的值的概率完全可以忽略。

> 因此，即便我们要考虑 999 个原假设为真的结局，某一张表值得我们注意的概率也是微乎其微。换言之，**几乎用不着对多重性作校正**。

**然后 Westfall 的反转**：不做二分化反倒更好。构造两个正交统计量：

- $S_1$ = 两组均值之**和**
- $S_2$ = 两组均值之**差**

两者的标准误都是

$$
\mathrm{SE}=\sqrt{0.25^2\times\frac{2}{10}}=0.1118
$$

设阈值 0.5。**若 $S_1>0.5$**，就用 $S_2$ 检验 $H_{0,2}:E[S_2]=0$；否则径直舍弃该结局。

在 $H_{0,1}:E[S_1]=0$ 下，$S_1\sim N(0,0.1118^2)$，阈值 0.5 距期望值 **4.47 个标准误**。超过它的概率是 **0.00000387**，约 ¼ 百万分之一。

`code/chapter-10.R` 第 11 节：

```text
  均值 0、标准差 0.25 时，表达量 >= 1 的概率 = 0.0000317
  （书上印 0.0000317；阈值 1 距均值 4 个标准差）
  20 个样本中至少 4 个这样的值的概率 = 4.873e-15

  连续策略：S1 = 两组均值之和，SE = sqrt(0.25^2 * 2/10) = 0.1118
  阈值 0.5 距 0 有 4.472 个标准误
  原假设下超过阈值的概率 = 3.872e-06（书上印 0.00000387）
  二分化策略的门槛概率 0.0000317 是它的 8.2 倍
```

**连续测量把「值得一检」的比例又压低了一个量级。**

**Westfall 的 take-home message**（Senn 的转述）：

> 在特定情形下，运用巧妙的策略有助于规避多重性问题。结局已被二分化的地方，所得检验的某些有趣特征可能容许使用这类策略。然而，**这并不构成支持二分化的论据**，事实上，在测量为连续的情形下更应努力寻找巧妙的策略。

**这一节的正确读法**：不是「二分化好」，而是「**离散性制造了一个可以被利用的结构**」。为了利用它去二分化，是把因果搞反了。

---

## 10.A 技术附录

### 10.A.1 Bonferroni 校正下的个体效能

设样本量恰好使一个**未经校正**的检验在规模 $\alpha/2$（双侧）下具有 $1-\beta$ 的效能。令

$$
k=\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)
$$

设临床相关差异为 $\Delta$、标准误为 $\gamma$、检验统计量为 $t$、$z$ 为标准正态变量，则 $\Delta/\gamma=k$。

**验证**：

$$
P[|t/\gamma|>\Phi^{-1}(1-\alpha/2)]=P[|t|>\Phi^{-1}(1-\alpha/2)\gamma]
=P[z>\Phi^{-1}(1-\alpha/2)-\Delta/\gamma]
$$

$$
=P[z>\Phi^{-1}(1-\alpha/2)-k]=P[z>-\Phi^{-1}(1-\beta)]=1-\beta
$$

施加 Bonferroni 校正后，效能**近似**为

$$
P[t>\Phi^{-1}\{1-\alpha/(2n)\}\gamma]=P[z>\Phi^{-1}\{1-\alpha/(2n)\}-k] \tag{10.A.1}
$$

**算例**：$\alpha=0.05$，$1-\beta=0.2$，则 $\Phi^{-1}(0.975)=1.96$、$\Phi^{-1}(0.8)=0.84$，$k=2.8$。若 $n=6$，则 $\Phi^{-1}[1-0.05/12]=2.638$，需要

$$
P(z>2.638-2.8)=P(z>-0.162)=0.57
$$

（复算见前：用未舍入的 $k=2.8016$ 得 0.5649。）

### 10.A.2 Bonferroni 校正下至少一个检验显著的效能

**两个根本性的简化假设**：

1. 诸取值在给定某一**潜变量** $\Lambda$ 的条件下相互独立；
2. 所瞄准的是某个**共同的效应量**（临床相关差异与标准差之比）。

（当然也假定结局服从正态分布。）

设潜变量为 $\Lambda$，条件独立的各测量与 $\Lambda$ 的相关为 $\rho$，容忍的 Ⅰ 类错误率为 $\alpha$，Bonferroni 校正后每个检验取 $\alpha/n$。不妨设检验统计量方差为 1、正值导致拒绝。则各测量的**条件方差**为 $1-\rho$，$\Lambda$ 的方差为 $\rho$。给定 $\Lambda=\lambda>0$，某个检验**不**拒绝的概率为

$$
\Phi\!\left(\frac{z_{\alpha/n}-\lambda}{\sqrt{1-\rho}}\right)
$$

因此在给定 $\Lambda$ 的条件下，$n$ 个检验中至少一个显著的概率为

$$
1-\left[\Phi\!\left(\frac{z_{\alpha/n}-\lambda}{\sqrt{1-\rho}}\right)\right]^n
$$

而 $\Lambda=\lambda$ 的密度是

$$
\phi\!\left(\frac{\lambda-\Delta}{\sqrt{\rho}}\right)
$$

于是至少拒绝一个原假设的效能为

$$
\int_{-\infty}^{\infty}\phi\!\left(\frac{\lambda-\Delta}{\sqrt{\rho}}\right)
\left\{1-\left[\Phi\!\left(\frac{z_{\alpha/n}-\lambda}{\sqrt{1-\rho}}\right)\right]^n\right\}d\lambda
=1-\int_{-\infty}^{\infty}\left[\Phi\!\left(\frac{z_{\alpha/n}-\lambda}{\sqrt{1-\rho}}\right)\right]^n d\lambda
\tag{10.A.2}
$$

**（第二行原书印刷时漏掉了被积函数里的先验密度 $\phi\!\left(\frac{\lambda-\Delta}{\sqrt{\rho}}\right)$，见原书问题 #46。按第一行复算。）**

**教学补充：这个模型在说什么。** $\Lambda$ 是「真实的、共同的治疗效应」；给定 $\Lambda$ 之后，各结局的测量误差相互独立。$\rho$ 越大，说明结局之间越是被同一个 $\Lambda$ 驱动——**换句话说，它们测的是同一件事**。$\rho\to1$ 时，$n$ 个结局退化成 1 个，Bonferroni 却仍按 $n$ 校正，于是效能崩塌。

### 10.A.3 多个治疗与安慰剂比较时的条件 Ⅰ 类错误

**设定**：每组人数相等，公共方差已知。各治疗组的均值已除以各自标准误，因而每个方差为 1。原假设下这些均值有相同的期望，设该期望为 0。**任意两个标准化均值之差的标准误为 $\sqrt2$。**

设安慰剂的均值为 $m_0$，其余为 $m_1,\dots,m_n$。设 $z_c$ 是标准正态的临界值，由目标 Ⅰ 类错误率与是否施加 Bonferroni 决定，例如 $z_c=\Phi^{-1}[1-\alpha/(2n)]$。

**以 $m_0=x$ 为条件**。第 $i$ 个治疗与安慰剂的差异显著，当且仅当

$$
m_i-x>z_c\sqrt2\quad\text{或}\quad m_i-x<-z_c\sqrt2
$$

即 $m_i>x+z_c\sqrt2$ 或 $m_i<x-z_c\sqrt2$。由于 $m_i$ 服从标准正态，这个概率是

$$
\psi(x,z_c)=\Phi(x-z_c\sqrt2)+1-\Phi(x+z_c\sqrt2) \tag{10.A.3}
$$

由于 $n$ 个治疗的均值相互独立，**全部 $n$ 个对比都显著**的条件概率为

$$
\{\psi(x,z_c)\}^n \tag{10.A.4}
$$

乘以安慰剂组均值的边际密度再积分，得到全部 $n$ 个对比都显著的概率：

$$
\varphi(n,z_c)=\int_{-\infty}^{\infty}\frac{1}{\sqrt{2\pi}}e^{-x^2/2}\{\psi(x,z_c)\}^n\,dx \tag{10.A.5}
$$

按条件概率的定义，在前 $n-1$ 个都显著的条件下第 $n$ 个显著的概率是

$$
\xi(n,z_c)=\frac{\varphi(n,z_c)}{\varphi(n-1,z_c)} \tag{10.A.6}
$$

**（原书正文末尾写「Expression (10.6) can then be evaluated numerically」，应为 (10.A.6)。见原书问题 #45。）**

---

## 教学补充

### 补充 10.1　Boole 不等式是 Bonferroni 的全部

Bonferroni 校正之所以能活到今天，只因为它**不需要任何假设**：

$$
P\left(\bigcup_i A_i\right)\le\sum_i P(A_i)
$$

这个不等式对**任意**事件集合成立，不要求独立、不要求同分布、不要求连续。代价是它**通常不紧**——`code/chapter-10.R` 第 6 节已经量过：$\rho=0.95$ 时名义 5%、实际 1.9%。

**推论**：任何声称「Bonferroni 在这里不适用」的说法，都必须说清它想用什么**额外的假设**去换更紧的界。如果只是想说「太保守」，那不是不适用，那是**取舍**。

### 补充 10.2　Holm 为什么保持 FWER

Holm 的 FWER 证明用的是**闭合原理**：Holm 程序恰好等价于「对每个假设 $H_i$，检验它自己以及所有包含它的交集假设，取最小的 P 值」。因为闭合程序按定义控制 FWER，Holm 也就控制了。

**这也解释了为什么 Holm 比 Bonferroni 强却同样安全**：Bonferroni 对每个假设都用 $\alpha/m$（最坏情形），Holm 只在「前面都拒绝了」之后才放宽到 $\alpha/(m-1)$、$\alpha/(m-2)$……**放宽的每一步都以上一步的拒绝为条件**，而那个条件已经把 FWER 的预算省下来了。

### 补充 10.3　图 10.2 的直觉：相关越高，检验越多越吃亏

10.A.2 的潜变量模型给出一个干净的直觉：**$\rho$ 衡量「$n$ 个结局有多像同一个结局」。**

- $\rho$ 小：$n$ 个结局各测各的，Bonferroni 校正后仍然「东方不亮西方亮」，析取效能上升。
- $\rho$ 大：$n$ 个结局基本是同一个东西的 $n$ 次测量，Bonferroni 按 $n$ 校正就是在**惩罚重复**，析取效能下降。

**交叉点在 $\rho\approx0.75$–0.80**（精确值 $k=2$：0.797，$k=5$：0.768，$k=10$：0.747；见 `code/chapter-10.R` 第 4 节）。这些数不是普适常数，它们依赖效应量（这里取「单次检验 80% 效能」）。但**交叉点存在**这件事是普适的。

### 补充 10.4　条件错误率的机制：共同对照

10.2.10 与 10.A.3 的核心是**共享对照**。$n$ 个剂量都与**同一个**安慰剂组比较，于是安慰剂组的抽样误差在 $n$ 个对比里**重复出现**。

设安慰剂组的观测均值偏低 $\epsilon$，则每个对比的观测差异都被抬高 $\epsilon$。这**不是一个独立的随机事件重复 $n$ 次**，而是**一个随机事件被放大了 $n$ 倍**。所以「前面都显著」这条信息里，包含了「安慰剂可能偏低」这条信息——而后者会**提高**下一个也显著的概率。

**推论**：条件错误率问题在**共享对照**的设计里最严重（剂量探索、多臂试验），在**独立对照**的设计里不存在（每个对比有自己的对照组）。这也是为什么 Dunnett 检验（专门处理多治疗对一对照）比一般的 Bonferroni 更有效率。

### 补充 10.5　FDR 的 BH 程序

Benjamini–Hochberg 程序：

1. 把 $m$ 个 $P$ 值从小到大排序 $P_{(1)}\le\cdots\le P_{(m)}$；
2. 找最大的 $k$ 使得 $P_{(k)}\le\frac{k}{m}q$；
3. 拒绝 $P_{(1)},\dots,P_{(k)}$。

**与 Holm 的对照**：Holm 从**最小**的 P 值开始，逐个比较 $\alpha/(m-i+1)$，一遇到不显著就**停**；BH 从**最大**的 P 值开始往回找，找到第一个满足条件的就**全拒绝**。

**BH 保证的是**：在**独立**（或正相关）条件下，$\mathrm{FDR}\le\frac{m_0}{m}q\le q$。**注意这个「$m_0/m$」**：当真零假设很少时，BH 实际上比名义 $q$ 更保守——这也是它比 Bonferroni 强的原因之一。

### 补充 10.6　Dawid 悖论的频率学派版本：winner's curse

同一个现象，频率学派有一个更朴素的叫法：**赢家诅咒**（winner's curse）。

从 $k$ 个治疗里挑观测均值最大的那个，它的观测均值**系统性偏高**。`code/chapter-10.R` 第 10 节的模拟里，先验方差 1 时偏倚是 0.074，先验方差 0.01 时是 0.313。

**两个学派的处理方式**：

| | 频率学派 | 贝叶斯 |
|---|---|---|
| 承认偏倚吗 | 承认，且必须校正 | 承认，但**不必**显式校正 |
| 怎么处理 | 对选择机制建模（如 $k$ 个次序统计量） | 先验已经隐含了选择结构 |
| 代价 | 需要知道 $k$ 与选择规则 | 需要先验正确 |

**Senn 的立场**（第 19 章会展开）：选择悖论说明的不是「贝叶斯更好」或「频率学派更好」，而是**两个学派在处理「多个决策者」时都有共同的弱点**（10.2.11 节那句）。

---

## 案例 10.1　一个五项终点的试验，五种分析

> **数据为教学构造，不是原书数据。** 原书本章没有给出可复算的数据集。

设一项试验比较新药与安慰剂，预设 5 个终点：FEV₁、FVC、PEF、症状评分、急救药使用次数。观测到的双侧 $P$ 值为

$$
(0.001,\ 0.012,\ 0.021,\ 0.038,\ 0.29)
$$

### 五种分析

| 方法 | 阈值 | 拒绝的终点 | 说明 |
|---|---|---|---|
| **不校正** | 0.05 | 1, 2, 3, 4 | 4 个 |
| **Bonferroni** | 0.01 | 1 | 1 个 |
| **Holm** | 0.01, 0.0125, 0.0167, 0.025, 0.05 | 1, 2 | 2 个 |
| **BH（$q=0.05$）** | $k\times0.01$ | 1, 2, 3, 4 | 4 个 |
| **闭合检验（$F$ 型）** | 视交集而定 | 通常介于 Holm 与 BH 之间 | 需指定交集检验 |

**Holm 的逐步计算**：

1. $P_{(1)}=0.001\le0.05/5=0.01$ ✓ 拒绝
2. $P_{(2)}=0.012\le0.05/4=0.0125$ ✓ 拒绝
3. $P_{(3)}=0.021\le0.05/3=0.0167$ ✗ **停止**
4. 后面的不再检验

**BH 的计算**（从大到小找）：

1. $P_{(5)}=0.29\le0.05\times5/5=0.05$？ ✗
2. $P_{(4)}=0.038\le0.05\times4/5=0.04$？ ✓ **找到**，拒绝前 4 个

### 这个案例要说明什么

**同一批数据，五种方法给出 1 个、2 个、4 个三种答案。** 这不是方法「对错」的问题，而是**它们在控制不同的东西**：

- Bonferroni 保证「**一个都不错**」——代价是只承认最强的那个。
- Holm 保证同一个 FWER，但放宽了后续的阈值——多承认一个。
- BH 保证「**错的占已发现的 5% 以内**」——承认四个，其中期望至多 0.2 个是假的。
- 不校正：期望 0.25 个假阳性（$5\times0.05$），但没有任何保证。

**Senn 的立场**（本章的主线）：这个选择**不是统计问题，是决策问题**。要先说清「错了会怎样」，才知道该选哪个。

### 一个容易被忽略的细节

第 4 个终点 $P=0.038$ 在 BH 下被拒绝，在 Holm 下没有。**这不是矛盾，是两种错误率的不同几何。** Holm 从最小端推进，遇到 0.021 > 0.0167 就停，后面即使有 0.038 也轮不到；BH 从最大端回退，0.038 刚好卡在 $0.04$ 的门槛下。

**实践含义**：如果一个试验的 $P$ 值分布是「一个极强 + 几个中等」，Holm 和 BH 会给出相近的答案；如果是「一片中等、没有极强」，BH 会明显多检出。**这个差别在方案设计阶段就该想清楚**，而不是等数据出来再挑方法。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　FWER 的定义</div>
<p>设做了 $m=3$ 个独立检验，每个在 $\alpha=0.05$ 水平进行。</p>
<p>（1）写出 FWER 的精确表达式并计算。</p>
<p>（2）若改为每个在 $\alpha/3$ 水平进行，FWER 是多少？</p>
<p>（3）Bonferroni 不等式给出的上界是多少？它与（2）的精确值差多少？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）独立时 $\mathrm{FWER}=1-(1-0.05)^3=1-0.857375=0.1426$。</p>
<p>（2）$1-(1-0.05/3)^3=1-(0.98333)^3=1-0.95082=0.04918$。</p>
<p>（3）上界是 $3\times(0.05/3)=0.05$。精确值 0.04918 比上界低 0.00082——**Bonferroni 在独立时几乎不保守**。保守性要等正相关出现才显著（见 10.2.4 的表格）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　四种效能</div>
<p>某试验有 4 个终点，彼此独立，每个都有真实效应，单个检验效能 0.75。</p>
<p>（1）个体效能、析取效能、合取效能各是多少？</p>
<p>（2）若对 4 个终点施加 Bonferroni 校正（$\alpha=0.05$ 双侧），个体效能降到多少？析取效能呢（设 $\rho=0$）？</p>
<p>（3）用一句话说明为什么（2）的两个答案方向相反。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）个体 0.75；析取 $1-0.25^4=1-0.003906=0.9961$；合取 $0.75^4=0.3164$。</p>
<p>（2）Bonferroni 后临界值从 $z_{0.975}=1.960$ 升到 $z_{1-0.05/8}=2.4977$。设原效应量 $k=1.960+z_{0.75}=1.960+0.674=2.6345$。新个体效能 $=\Phi(2.6345-2.4977)=\Phi(0.1368)=0.5544$。析取 $=1-(1-0.5544)^4=1-0.0394=0.9606$。</p>
<p>（3）Bonferroni 抬高的是**每个检验各自的**门槛，所以个体效能从 0.75 降到 0.554；但「至少一个显著」只要有一个越过门槛就行，4 个机会合起来仍然有 0.96。**门槛升高与机会变多是两股相反的力量**，谁占上风取决于相关结构——这里 $\rho=0$，机会占上风。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　Bonferroni 的保守性</div>
<p>$n=4$ 个等相关的标准正态检验，$\rho=0.9$，目标 FWER $=0.05$。</p>
<p>（1）用 $P(\text{全部不拒绝})\approx$ 什么来估算实际 FWER？提示：$\rho\to1$ 时四个检验等价于一个。</p>
<p>（2）精确计算（可用 `code/chapter-10.R` 第 6 节的函数）并比较。</p>
<p>（3）这个结果对「Bonferroni 是万能的」这一说法意味着什么？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）$\rho\to1$ 时四个检验完全等价，$P(\text{全部不拒绝})=P(\text{一个不拒绝})=1-2[1-\Phi(z_{0.99375})]$。临界值 $z_{0.99375}=2.4977$，所以 FWER $\to2\times(1-\Phi(2.4977))=2\times0.00625=0.0125$。</p>
<p>（2）精确值 0.0259（`code/chapter-10.R` 第 6 节的 `fwerEquicorrelated(qnorm(1-0.05/8), 4, 0.9)` 同款积分）。它比 $\rho=1$ 的极限 0.0125 高一倍，因为 $\rho=0.9$ 还留着 $1-\rho=0.1$ 的独立成分。</p>
<p>（3）它说明 Bonferroni 的「万能」只体现在**安全性**上：FWER 从不超过 $\alpha$。它**不**体现在**效率**上：$\rho=0.9$ 时只用了 2.6% 的预算，剩下 2.4 个百分点白扔。要用上这部分，必须引入相关结构的假设（多元检验、闭合检验、FDR）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　条件错误率</div>
<p>五个剂量对安慰剂，每个对比双侧 0.01。用 10.A.3 的模型。</p>
<p>（1）第一个对比的显著率是多少？</p>
<p>（2）第五个对比的条件显著率约是多少？是第一个的多少倍？</p>
<p>（3）若把每个对比改成双侧 0.05（不做 Bonferroni），第五个的条件率会更高还是更低？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）0.01（边际水平，无条件）。</p>
<p>（2）约 0.466（`code/chapter-10.R` 第 5 节），是第一个的 46.6 倍。</p>
<p>（3）会更高。临界值 $z_c$ 从 2.576 降到 1.960，每个 $\psi(x,z_c)$ 都变大，$\varphi(n)/\varphi(n-1)$ 也随之上升。直观上：门槛越低，「安慰剂偏低」这个共同误差越容易把多个对比同时推过门槛，条件率上升得更快。这正说明**条件错误率不是 Bonferroni 造成的，而是共享对照造成的**——Bonferroni 只是把它藏了起来。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　相干与相容</div>
<p>三个假设，用 chi-square 交集检验，$\alpha=0.05$。</p>
<p>（1）$z=(2.0,2.0,0.5)$。全局拒绝吗？哪些单个假设可以宣布？</p>
<p>（2）$z=(1.5,1.5,1.5)$。全局拒绝吗？有几个可以宣布？这是什么现象？</p>
<p>（3）解释为什么「相干性」是**定义保证**的，而「相容性」不是。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）全局 $\chi^2_3=4+4+0.25=8.25$，$P=0.041$，拒绝。$H_{100}$ 需要 $H_{100}$（$P=0.046$）、$H_{110}$（$\chi^2_2=8$，$P=0.018$）、$H_{101}$（$\chi^2_2=4.25$，$P=0.119$）全部拒绝——**$H_{101}$ 不拒绝，所以 $H_{100}$ 不能宣布**。同理 $H_{010}$ 也不能。$H_{001}$ 单独 $P=0.618$，本来就不显著。**一个都不能宣布**——这是不相容。</p>
<p>（2）全局 $\chi^2_3=6.75$，$P=0.080$，**不拒绝**。既然全局没拒绝，相干性禁止宣布任何单个假设。**零个**。这不是不相容（不相容要求全局**被拒绝**），而是相干性在起作用。</p>
<p>（3）相干性是**拒绝规则的一部分**：规则说「必须所有上层都拒绝才允许拒绝」，所以按规则操作自然满足。相容性是一个**关于结果的断言**（全局拒绝 ⟹ 至少一个单个拒绝），它需要额外的数学性质，而一般的交集检验不保证。$\chi^2$ 型的交集检验在 $z$ 各分量大小相当时最容易出现不相容——因为 $\chi^2_3$ 把三个中等分量加起来就超临界了，而每个单独都不够。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　表 10.3 的算术</div>
<p>每组 10 人，共 4 个好、16 个差。</p>
<p>（1）用超几何分布验证 $x=4$ 的概率是 0.0433。</p>
<p>（2）验证单侧 $P$ 在 $x=4$ 时也是 0.0433。</p>
<p>（3）若改成 5 好 15 差，最小单侧 $P$ 是多少？为什么它低于 0.025？</p>
<p>（4）若一共只有 3 个好、17 个差，最小单侧 $P$ 是多少？结论是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）$P(X=4)=\binom{4}{4}\binom{16}{6}/\binom{20}{10}=8008/184756=0.04334$。</p>
<p>（2）$x=4$ 是最大可能值，所以 $P(X\ge4)=P(X=4)=0.0433$。</p>
<p>（3）$P(X=5)=\binom{5}{5}\binom{15}{5}/\binom{20}{10}=3003/184756=0.01625$。它低于 0.025 是因为**边际从 4/16 变成 5/15 后，最极端的表变得更极端了**——5 个好全落在干预组，比 4 个好全落在干预组更不可能发生。</p>
<p>（4）$P(X=3)=\binom{3}{3}\binom{17}{7}/\binom{20}{10}=19448/184756=0.1053$。远高于 0.025，**这个检验永远不可能显著**，应当从 Bonferroni 的计数里剔除。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　Holm 与 BH 的差别</div>
<p>$m=6$ 个 P 值：$0.004,\ 0.009,\ 0.020,\ 0.031,\ 0.044,\ 0.30$。$\alpha=q=0.05$。</p>
<p>（1）Bonferroni 拒绝几个？</p>
<p>（2）Holm 拒绝几个？写出每一步的比较。</p>
<p>（3）BH 拒绝几个？</p>
<p>（4）如果这 6 个检验都是真的零假设，哪个方法的 FWER 被控制在 0.05？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）阈值 $0.05/6=0.00833$。只有 0.004 通过。**1 个**。</p>
<p>（2）Holm：</p>
<ul>
<li>$0.004\le0.05/6=0.00833$ ✓</li>
<li>$0.009\le0.05/5=0.010$ ✓</li>
<li>$0.020\le0.05/4=0.0125$ ✗ 停</li>
</ul>
<p>**2 个**。</p>
<p>（3）BH 从大到小：$0.30\le0.05$？✗；$0.044\le0.05\times5/6=0.0417$？✗；$0.031\le0.05\times4/6=0.0333$？✓ 找到。拒绝前 4 个。**4 个**。</p>
<p>（4）Bonferroni 与 Holm 都控制 FWER $\le0.05$；BH 在全部为零假设时 $m_0=m$，FDR $=q$ 也退化为 FWER 控制，但**只在独立或正相关条件下**。严格说，BH 在全零时 FWER $=P(V\ge1)=P(R\ge1)\le q$，所以也控制；但**有假零假设时** BH 的 FWER 会超过 0.05（见演示 10.4 里 FWER 到 0.41）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　门控的逻辑</div>
<p>某骨质疏松试验把骨密度设为主要终点（$P=0.001$），把总体骨折、椎骨骨折、腕部骨折、髋部骨折设为次要终点（$P$ 分别为 0.03、0.02、0.15、0.40）。</p>
<p>（1）按门控逻辑，能否宣称「骨折率改善」？</p>
<p>（2）Senn 会怎么评价这个设计？用「稻草人」这个词。</p>
<p>（3）如果主要终点换成骨折率（$P=0.04$），次要终点不变，结论会变吗？这说明了什么？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）门控逻辑说：主要终点显著，所以「至少犯一个 Ⅰ 类错误」的保证已经给出，次要分析可以进行。但**「可以进行」不等于「可以宣称」**——次要终点的 4 个检验没有做任何多重性校正，其中 2 个显著完全可能是偶然（$1-0.95^4=0.185$ 的 FWER）。</p>
<p>（2）Senn 会说这正是 10.2.8 描述的「稻草人」：骨密度是**弱得多**的终点，几乎注定显著；用它做门控，等于用一个廉价的通行证换取对四个骨折终点的自由探索权。**要紧的是骨折率，而骨折率被降级成了次要终点。**</p>
<p>（3）结论会变。骨折率 $P=0.04$ 做主终点时，整个试验的结论就变成「骨折率有边缘性改善」，而次要终点里的骨密度、椎骨骨折都是**支持性**证据而非替代。这说明：**门控的正当性完全取决于主要终点是不是真的主要。** 把主要终点设弱，门控就退化成了「先随便过一关，然后想看看什么就看什么」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　Dawid 悖论的边界</div>
<p>用 `code/chapter-10.R` 第 10 节的设定：$k=10$、$n=20$、$\sigma^2=1$、$\mu_0=0$。</p>
<p>（1）若先验方差 $\gamma^2=1$，观测到被选中者的 $\bar X=2.0$，后验均值是多少？</p>
<p>（2）若先验方差 $\gamma^2=0.01$，同样的 $\bar X=2.0$，后验均值是多少？</p>
<p>（3）两个后验的差别说明了什么？「贝叶斯不必校正」这句话在哪个意义上成立？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）$\sigma^2/n=0.05$。后验均值 $=(2/0.05)/(1/0.05+1/1)=40/21=1.905$。</p>
<p>（2）$(2/0.05)/(1/0.05+1/0.01)=40/(20+100)=0.333$。</p>
<p>（3）差别说明**先验在替选择做校正**。$\gamma^2=0.01$ 时先验说「各治疗均值几乎都在 0 附近」，于是观测到 2.0 会被大幅拉回 0.33——这实际上是先验在说「2.0 太极端了，更可能是选择偏倚」。而 $\gamma^2=1$ 时先验宽松，只拉回到 1.905。</p>
<p>「贝叶斯不必校正」成立于：**给定 $\bar X$ 与先验，后验是唯一的，选择机制不进入公式**。但它**不**意味着「贝叶斯免费」：校正的活儿由先验干了，而先验必须说清 $k$ 个治疗之间的离散程度。先验错了，后验就错。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　综合判断</div>
<p>一位同事说：「我们的试验有 12 个终点，全都 $P<0.05$，所以药肯定有效。Bonferroni 校正太保守了，我们不做。」</p>
<p>（1）指出这句话里**正确**的部分。</p>
<p>（2）指出它**遗漏**的关键信息。</p>
<p>（3）如果你是统计审评员，会要求补充什么？</p>
<p>（4）如果 12 个终点**彼此独立**且**全部为零假设**，全部 $P<0.05$ 的概率是多少？这个数与你的判断有什么关系？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）正确：Bonferroni 在正相关下确实保守（10.2.4 第三条批评，$\rho=0.95$ 时实际 FWER 只有 1.9%）。而且 12 个终点全部显著，确实不像是纯偶然。</p>
<p>（2）遗漏：<strong>这 12 个终点是事先指定的吗？</strong>如果是事后从更多终点里挑出来的，那「全部显著」这个事实本身就经过了筛选。<strong>它们相关吗？</strong>如果高度相关，12 个「独立证据」其实只有 1–2 份信息。<strong>每个的效应量多大？</strong>$P<0.05$ 在 $n$ 很大时可以对应极小的效应。</p>
<p>（3）要求：方案里预设的终点清单与检验顺序；相关结构（或至少报告终点间的相关系数）；每个终点的效应量与置信区间；以及为什么不做任何校正的书面理由。</p>
<p>（4）$0.05^{12}=2.4\times10^{-16}$。这个数极小，说明「纯偶然」解释不通——但**这不等于「药有效」**，因为还有第三种可能：**筛选**。如果这 12 个是从 100 个里挑出来的，那么「至少 12 个显著」的概率要高得多。**低 P 值排除的是「无筛选的纯偶然」，不是「有筛选的纯偶然」。**</p>
</div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多重性 | multiplicity | 同一试验中做多个检验带来的问题 |
| 族错误率 | family-wise error rate (FWER) | $P(\text{至少一次 Ⅰ 类错误})$ |
| 逐比较错误率 | per comparison error rate (PCER) | $E[V/m]$ |
| 错误发现率 | false discovery rate (FDR) | $E[V/R]$，$R>0$ 时 |
| 个体效能 | individual power | 拒绝某一个特定假设的概率 |
| 平均效能 | average power | 正确拒绝的假假设的平均个数 |
| 析取效能 | disjunctive power | 至少拒绝一个假假设的概率 |
| 合取效能 | conjunctive power | 全部目标假设都被拒绝的概率 |
| Bonferroni 校正 | Bonferroni correction | 每个检验在 $\alpha/n$ 水平进行 |
| Šidák 校正 | Šidák correction | $1-(1-\alpha)^{1/n}$，要求独立 |
| Holm 程序 | Holm's procedure | 逐步下降的 Bonferroni |
| 闭合检验程序 | closed test procedure | 对交集闭合的假设集合逐层检验 |
| 相干性 | coherence | 上层不拒绝则下层不得拒绝 |
| 相容性 | consonance | 全局拒绝 ⟹ 至少一个单个拒绝 |
| 条件错误率 | conditional error rate | 给定前面显著时下一个仍犯错的概率 |
| 门控 | gate-keeper | 主要分析作为进入次要分析的条件 |
| 稻草人终点 | man of straw endpoint | 几乎注定显著的弱终点 |
| 整体水平 | global level | 全部治疗相等的检验的水平 |
| 多重水平 | multiple level | 全部两两比较的 FWER |
| 选择悖论 | selection paradox | Dawid 1994，后验与选择机制无关 |
| 赢家诅咒 | winner's curse | 选出最大值导致的系统性高估 |
| 离散检验 | discrete test | 统计量取离散值，某些水平不可达 |
| 最小可达 P | minimum attainable P | 给定边际合计下最极端表的 P |
| 逐步下降 | step-down | 从最小 P 值开始逐个比较 |
| 逐步上升 | step-up | 从最大 P 值开始往回找（BH） |

## 易错点

- **把「多重性」当成算术问题。** 它不是「做了 $n$ 个检验所以除以 $n$」，而是「你想控制哪一类错误率」。FWER、PCER、FDR 是三个不同的目标，对应的校正完全不同。

- **以为 Bonferroni 削弱一切效能。** 它削弱的是**个体效能**。析取效能可能升（$\rho$ 小时）也可能降（$\rho$ 大时）。把这两件事混为一谈，就会得出「检验越多越糟」的错误结论。

- **以为 Bonferroni 需要独立性。** 恰恰相反，它**不需要任何假设**——这正是它唯一的优点。需要独立的是 Šidák。

- **以为「相关所以不用校正」。** 相关确实让 Bonferroni 保守，但「保守」不等于「不需要」。正确做法是用上相关结构（多元检验、闭合检验、FDR），而不是干脆不校正。

- **把「条件错误率」与「FWER」混为一谈。** FWER 控制的是「**预先指定的**那一组检验至少错一次」。条件错误率说的是「**看到前几个显著之后**，下一个还犯错的概率」。前者是设计阶段的保证，后者是看完数据之后你实际面对的风险。

- **把「相干」与「相容」当成同义词。** 相干是**规则的性质**（不许跳级），相容是**结果的性质**（全局拒绝时至少有一个单个拒绝）。闭合程序保证前者，不保证后者。

- **以为「全局 $F$ 检验显著」就给了两两比较的许可证。** 治疗多于三个时，全局检验不控制多重水平 $\alpha$。而且如果组里有一个「稻草人」（比如明知有效的标准药），全局检验几乎必然显著，什么也没证明。

- **以为 Dawid 悖论说明「贝叶斯不用管多重性」。** 它说明的是「后验不依赖选择机制」。校正的活儿由**先验**干了。先验越紧，校正越强；先验错了，后验就错。

- **以为 FDR 是「更宽松的 FWER」。** 它们控制的是**不同的量**：FWER 是「犯错的可能性」，FDR 是「犯错的浓度」。BH 的 FWER 可以到 0.41，同时 FDR 保持在 0.05。

- **以为「离散检验达不到显著」是缺陷。** 在多重性语境下它是**优点**：达不到显著的检验可以从计数里剔除，从而减轻其他检验的校正负担（Tarone 1990、Westfall 2011）。

- **把 Westfall 的结论读成「二分化好」。** 他自己明确否认。正确读法是「离散性制造了一个可被利用的结构；但为了利用它去二分化，是把因果搞反了」。

- **以为 Bonferroni 的 $n$ 是「试验里所有检验的个数」。** 它是「**你决定纳入校正家族**的检验个数」。家族怎么定是**方案阶段**的决策，不能等数据出来再定。这也是 Senn 反复强调「写进方案」的原因。

## 原书问题记录

本章新增 7 条（编号接第 9 章）：

- **#44**（p. 184、p. 201）「六个结局把 80% 的个体效能降至 57%」。按书上的算例 $k=2.8$ 复算得 $P(z>-0.162)=0.5643$；按未舍入的 $k=2.8016$ 得 0.5649。**两者都是 56%，不是 57%。** 疑为笔误或中间步骤舍入方向不一致。

- **#45**（p. 202）10.A.3 末尾「Expression (10.6) can then be evaluated numerically」。应为 **(10.A.6)**。本章式 (10.6) 不存在（正文只到 (10.1)），显系交叉引用错误。

- **#46**（p. 201）式 (10.A.2) 的第二行漏掉了被积函数里的先验密度 $\phi\!\left(\frac{\lambda-\Delta}{\sqrt{\rho}}\right)$，只留下 $\left[\Phi(\cdot)\right]^n$。按第一行，正确的第二行应当是 $1-\int\phi\!\left(\frac{\lambda-\Delta}{\sqrt{\rho}}\right)\left[\Phi\!\left(\frac{z_{\alpha/n}-\lambda}{\sqrt{1-\rho}}\right)\right]^n d\lambda$。**这是排版错误，不影响结论，但照抄会算错。**

- **#47**（p. 195）「many published trials have been analysed using a **Nonferroni** adjustment」。应为 **Bonferroni**。中文译本已径改为「Bonferroni」，未加注。

- **#48**（p. 187）「if it **dosen't** the analysis must be wrong」。应为 **doesn't**。

- **#49**（p. 198）「the important take home message from **Westfield's** paper」。应为 **Westfall's**。同一段前文拼写正确，此处误植。

- **#50**（图 10.3，p. 189）图上第 4、5 个点读作约 0.38 与 0.495；按 10.A.3 的公式复算为 0.369 与 0.466。前三点（0.010 / 0.099 / 0.243）与复算吻合到三位小数。**图可能由不同参数或手工绘制，量级结论（「接近 50%」）不受影响，但精确读图会得到与公式不一致的数。**

## 复习清单

- [ ] 我能说出一个哮喘试验为什么在没有任何作弊的情况下就能产生「数十甚至数百种比较」。
- [ ] 我能写出 FWER 的定义，并说明它与单个检验的 $\alpha$ 差在哪。
- [ ] 我能区分个体、平均、析取、合取四种效能，并各举一个关心它的场景。
- [ ] 我能复述 10.2.1 的两方论证（设计最优化 vs Lindsey 的反驳）。
- [ ] 我能说明 10.2.2 的「心理筛选」论证为什么把问题从概率挪到了人。
- [ ] 我能说出 10.2.3 的两条非议，以及 Hilden 的「每位患者自行指定合并方式」。
- [ ] 我能用 Boole 不等式一行证明 Bonferroni，并说明它为什么不需要独立性。
- [ ] 我能复算 $n=6$ 时个体效能降到约 56%，并说明书上为什么写 57%。
- [ ] 我能解释为什么 $\rho$ 大时检验越多析取效能反而越低。
- [ ] 我能说出 Hotelling $T^2$ 的 14 个混合备择是怎么数出来的。
- [ ] 我能解释 O'Brien 秩和为什么让「容量得到流量的两倍权重」。
- [ ] 我能说明裂区分析用于重复测量为什么是虚假类比（时间不能随机化）。
- [ ] 我能说明门控程序的逻辑，以及 O'Neill 论文标题**没有**说的那半句话。
- [ ] 我能解释整体 $F$ 检验为什么在治疗多于三个时不控制多重水平 $\alpha$。
- [ ] 我能复算图 10.3 的前三个点，并说明条件错误率的机制是「共享对照」。
- [ ] 我能给出一个「全局显著、单个都不显著」的数值例子。
- [ ] 我能区分相干与相容，并说明哪一个由定义保证。
- [ ] 我能复述 Dawid 悖论，并说明「贝叶斯不必校正」的代价是先验。
- [ ] 我能画出表 10.1 的九个格子，并写出 PCER、FWER、FDR 的公式。
- [ ] 我能说明 Senn 为什么认为 FDR 对**药物发现**比对**开发**更重要。
- [ ] 我能复算表 10.3 的 0.0433，并说明为什么这个检验可以从计数里剔除。
- [ ] 我能说明 5 好 15 差时最小 P 降到 0.0163 的机制。
- [ ] 我能复述 Westfall 的悖论式主张，并说明它**没有**主张什么。
- [ ] 我能说明「事后 ANOVA 式 $t$ 检验」的方差合并问题在什么情形下会膨胀 Ⅰ 类错误率。
- [ ] 我能对一个「12 个终点全部 $P<0.05$」的主张列出三条必须追问的信息。

> **下一讲**：[第 11 章　意向治疗、缺失数据与相关议题](11-itt-missing.html) —— 第 10 章反复出现一个前提：「所有要做哪些检验，写进方案」。第 11 章把这个前提往前推一步：如果**人**没有按方案做（退出、失访、不依从），分析该按「随机化的分组」还是「实际接受的治疗」？ITT 与 PP 各自的理论依据是什么，LOCF 为什么坏，以及「估计目标」这个框架为什么在 2019 年之后成了监管文件的关键词。
