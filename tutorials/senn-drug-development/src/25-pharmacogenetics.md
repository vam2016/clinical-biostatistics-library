# 第 25 章　关于药物遗传学、药物基因组学与个体化医学

> **对应原书**：第 25 章（印刷页 541–569；PDF 物理页 546–574，偏移 +5）。正文到印刷页 568，569 是技术附录 25.A。

> 「当我用一个词的时候，」汉普蒂·邓普蒂带着颇为轻蔑的语气说，「它就正是我挑选出来要它有的那个意思——不多也不少。」
> ——刘易斯·卡罗尔《爱丽丝镜中奇遇记》

## 学习目标

读完这一讲，你应该能够：

1. 说清基因座、等位基因、基因型、表型、纯合子、杂合子这几个词，并指出「基因」一词在遗传学里的两种用法分别对应统计学里的「因子」与「水平」。
2. 写出 Hardy–Weinberg 平衡下三种基因型的概率，并说明它成立需要哪四条假设。
3. 推导式 (25.4)：当等位基因 $a$ 对疾病为显性时，试验入组者中 $P(Aa)=2p/(1+p)$、$P(aa)=(1-p)/(1+p)$，并说明为什么这不是「小修正」。
4. 说明式 (25.1) 的 Hill 方程为什么不能精确穿过 $(0,0)$、$(1,0.5)$、$(2,1)$ 三点，以及这对「显性/加性/隐性」的解读意味着什么。
5. 用表 25.1–25.3 说明：一次交叉试验为什么**原理上**无法区分患者-治疗交互作用与测量误差。
6. 复述表 25.4 的四类变异来源与表 25.5 的三种设计各自能识别什么。
7. 写出交叉试验的自由度分解，并说明为什么 $t\ge 3$ 时患者-治疗交互作用可以**部分**识别。
8. 说明「患者-治疗交互作用是基因-治疗交互作用的上界」这一论断的两层含义。
9. 写出表 25.6 的六种对比及其权重，并验证式 (25.2) 的恒等式。
10. 解释图 25.5 与图 25.6 各自在比什么，以及为什么两个自由度为 1 的检验与一个自由度为 2 的检验不是「谁更保守」的问题。
11. 推导技术附录 25.A 的线性对比权重 $-2(1-p)$、$2(1-2p)$、$2p$，并说明杂合子组权重为什么会变号。
12. 算出图 25.8 的四个方差乘子，指出显性/隐性的最优等位基因频率，以及「知道该用哪个模型」本身值多少样本量。
13. 计算富集设计的盈亏平衡携带率，并说明为什么「格外罕见的等位基因」恰恰是富集最不划算的情形。
14. 推导式 (25.5)–(25.9)，并算出在 $\phi\le\theta$ 约束下检测收益的上限。
15. 列出「基线差值二分法」的五条问题，并说明每一条各自独立于其余四条。
16. 用 Nexium 的例子说明 NNT 如何随「何时量」而变，以及为什么同一个 NNT 可以对应「无穷」和「1」两个相反的决策含义。
17. 说明方差差异能排除什么、不能排除什么，并估算检测 20% 方差比所需的样本量。
18. 区分本章中**作者观点**、**领域共识**与**教学补充**，并指出哪些论断 Senn 自己标注为「我不知道」。

## 先修检查

这一讲假设你已经掌握：

- **方差分析与交互作用**：第 7 讲（基线）、第 8 讲（治疗效应）、第 9 讲（亚组）。本章的核心论证就是「没有重复就拟合不了交互作用」这一条，出自双向方差分析。
- **亚组分析的效能问题**：第 9 讲。本章 25.6 节说「第 9 章的问题在药物遗传学试验里格外尖锐」，前提是你知道那些问题是什么。
- **NNT 与二分化的代价**：第 8 讲 8.2.4 与 8.2.9。本章 25.9–25.10 节直接引用这两节。
- **交叉试验与携带效应**：第 17 讲。本章 25.3 节把重复交叉试验当成 n-of-1 序列，接的是第 18 讲。
- **生物等效性与个体比值法**：第 22 讲。本章 25.2.1 节用个体生物等效性作为「重复交叉」的讽刺性范例。

如果第 9 讲和第 8 讲的 NNT 部分没读，先回去读——本章有一半的力气花在拆解「亚组分析」与「应答者比例」这两个说法上。

缺的遗传学背景不用另找书：本章 25.1 节会把用到的全部术语讲一遍，深度刚好够用。Senn 自己在印刷页 546 说：「遗传学是一门迷人的领域，而我很不称职，只能算个外行的向导。」这句话是实话，不是谦辞——所以本讲会在需要的地方补足他略过的推导。

---

## 25.1　背景：一个挪动了球门柱的项目

### 25.1.1　三十年的承诺与零交付

Senn 在开篇列了一张时间表（印刷页 542–543），值得逐条抄下来：

| 年份 | 谁 | 承诺 |
|---|---|---|
| 1997 | Richard Sykes（Glaxo-Wellcome 董事长） | 治疗转向靶向化，**临床试验很快就会缩小** |
| 1999 | Francis Collins（美国人类基因组计划主任） | 基因检测将识别出应答者，出现「不断扩大的基因产物阵列」 |
| 2005 | Francis Collins | 「到 2020 年……将研发出新一代基于基因的定制药物」，针对糖尿病、心脏病、阿尔茨海默病、精神分裂症 |
| 2013 | FDA《为个体化医学铺路》 | 已「建立并塑造了一套监管基础设施」 |
| 2014 | 英国首相 | 3 亿英镑投资，「使英国在数年内引领世界的基因研究」 |

Senn 的判词（印刷页 543）：「我以为可以公允地说：这些不仅没有成为现实，而且短期内毫无成为现实的前景。」

> **作者观点**：这是全书语气最重的一段之一。Senn 不是否认遗传变异的存在，而是否认「变异已被证明主要来自遗传」这一**统计**主张。他把两者分得很开——印刷页 547：「我在这里的立场不是不相信遗传变异，而是我相信人类的轻信性（或者至少，许多人似乎在遗传上就倾向于轻信）。」

同一页他还点了一件事，后面 25.2.7 节会展开：**已确证的基因-治疗交互作用，多数是药代动力学的（身体对药物做了什么），而不是药效动力学的（药物对身体做了什么）。** 细胞色素 P450 2D6 的例子就属于前者——它改变的是血药浓度，不是受体的反应。这个区分很重要：代谢型交互作用通常可以用治疗药物监测（TDM）解决，不需要基因分型。

### 25.1.2　术语：因子与水平

遗传学里的「基因」（gene）一词有过两种用法（Elston 2000）：

- 早期多指**等位基因**（allele）——某个位置上的一个具体变体；
- 近代更精确地指**基因座**（locus，复数 loci）——那个位置本身。

Senn 指出，这正好对应统计学家的两种「水平/因子」用法（印刷页 543）：

| 遗传学 | 统计学 | 例子 |
|---|---|---|
| 基因座（位置） | **因子**（factor） | 「治疗」作为一个有若干取值的东西 |
| 等位基因（变体） | **水平**（level） | 「活性药」或「安慰剂」这两个具体取值 |

他说医学统计学家在这件事上同样出尔反尔：我们常说「治疗」，有时指「活性药或安慰剂二者之一」（因子），有时专指「与安慰剂相对的活性药」（水平）。**这个类比不是修辞装饰**：本章后面所有的「基因型分值」讨论，都建立在「基因座是因子、拷贝数是水平」这个框架上。

其余术语一次讲清：

- **基因型**（genotype）：遗传密码上的一个特定变体。
- **表型**（phenotype）：躯体表现上的一个特定变体。
- **纯合子**（homozygous）：某基因座上的两个等位基因相同。
- **杂合子**（heterozygous）：两个等位基因不同。

Senn 用的例子是发色（印刷页 543）：棕色对红色显性，所以两个棕发的人可能在基因型上不同——一个有两个棕色等位基因，另一个一棕一红。他加了一句私人的注：「鉴于我和我太太都是棕发，而我们的遗传学家女儿却是红发，我对这个简化例子格外偏爱！」

**三种基因型**（以 $A$、$a$ 两个等位基因为例）：$AA$（$A$ 纯合）、$Aa$（杂合）、$aa$（$a$ 纯合）。

### 25.1.3　遗传方式，以及一个剂量-反应的类比

常染色体显性遗传（ADI）：只要继承一个相关等位基因，表型就表达。例子：亨廷顿舞蹈病、强直性肌营养不良。因为是常染色体，男女受累均等。

常染色体隐性遗传（ARI）：必须继承两个拷贝（父母各一）。例子：囊性纤维化。

X 连锁（显性与隐性，如血友病）与 Y 连锁不在本章范围。

**关键的一步**（印刷页 544）：在药物遗传学里我们关心的不是疾病，而是「代谢药物的遗传能力」或「在受体层面对药物作出应答的能力」。而显性/隐性这套二分法并不覆盖全部情形。

Senn 于是引入一个类比：把「携带某等位基因的拷贝数」$0,1,2$ 当作**剂量**，把表型应答当作**反应**。这样就有了一个「剂量-反应」模型。三条曲线（图 25.1）：

- **显性**：一份拷贝就近乎完全应答；
- **隐性**：一份拷贝近乎零应答，两份才完全；
- **加性**：一份拷贝恰好一半。

原书图 25.1 的重新绘制见演示 25.1 的上半部分。这里有一个 Senn 没展开、但必须点破的技术细节：

**这三条曲线是用同一个 Hill 方程生成的**（式 25.1，见第 21 讲）：

$$Y=\frac{X^{\gamma}}{X^{\gamma}+\delta^{\gamma}} \tag{25.1}$$

只在 $X=0,1,2$ 三点可观测。但 Hill 方程**不可能精确穿过** $(0,0)$、$(1,0.5)$、$(2,1)$ 这三点：

- 要 $Y(1)=0.5$，必须 $\delta^{\gamma}=1$，即 $\delta=1$；
- 要 $Y(2)=1$，必须 $\delta=0$。

两者不能同时成立。取 $\delta=1$、$\gamma=10$ 时 $Y(1)=0.500000$（精确），但 $Y(2)=0.999024$——差 0.1%。$\gamma$ 越大右端越贴近 1，代价是曲线在 $X=1$ 附近越陡。

**这不是挑刺，而是本章后半段的一个伏笔**：所谓「显性/加性/隐性」，不是三个不同的生物学机制，而是同一个方程的三组参数在三个观测点上的**近似**。25.5 节讨论「该用哪个对比」时，这个区别会变成实打实的样本量差别。

### 25.1.4　Hardy–Weinberg 平衡

Hardy–Weinberg（H–W）平衡是一条关于等位基因频率与基因型频率之关系的陈述。它严格只适用于**无限大、完全混合、随机交配、无进化选择**的群体。

设等位基因 $a$ 的概率为 $p$（则 $A$ 为 $1-p$）：

| 基因型 | 等位基因 | 概率 |
|---|---|---|
| $A$ 纯合 | $AA$ | $(1-p)^2$ |
| 杂合 | $Aa$ | $2p(1-p)$ |
| $a$ 纯合 | $aa$ | $p^2$ |

三者之和恒为 1。

> **教学补充**：注意原书正文与图表用的参数化不同。印刷页 545 的表格写「$A$ with probability $p$」，所以 $AA=p^2$；但图 25.2 的横轴是「Probability of allele $a$」，所以在图里 $AA=(1-x)^2$。两者都对，但读者对照时容易搞混。本讲统一用「$p$ = $a$ 的概率」，于是 $AA=(1-p)^2$、$aa=p^2$。对照原书表时记得换一次。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.1　Hardy–Weinberg 平衡与式 (25.4) 的选择效应</p>
    <p class="viz-sub">上半：三种基因型的频率随等位基因 a 的概率变化（原书图 25.2 的重新绘制）。下半：若 a 对疾病为显性，$AA$ 患者进不了试验，入组者中 $Aa$ 的比例被抬高多少（式 25.4）。教学构造，公式取自原书。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-p">等位基因 a 的概率 <output id="ch25-p-out">0.30</output></label>
        <input type="range" id="ch25-p" min="0.02" max="0.98" step="0.01" value="0.30">
      </div>
      <div class="ctl">
        <label for="ch25-sel">是否按疾病状态选择 <output id="ch25-sel-out">不选择</output></label>
        <input type="range" id="ch25-sel" min="0" max="1" step="1" value="0">
      </div>
    </div>
    <div id="fig-ch25-hw"></div>
    <div class="viz-readout prose" id="read-ch25-hw"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>AA</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Aa</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>aa</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>入组比例</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-hw");
    var read = document.getElementById("read-ch25-hw");
    var pEl = document.getElementById("ch25-p");
    var pOut = document.getElementById("ch25-p-out");
    var selEl = document.getElementById("ch25-sel");
    var selOut = document.getElementById("ch25-sel-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var p = +pEl.value;
      var sel = +selEl.value;
      pOut.textContent = p.toFixed(2);
      selOut.textContent = sel === 0 ? "不选择" : "a 对疾病显性";

      var ch = new S.Chart(host, {
        height: 320,
        xLabel: "等位基因 a 的概率 p",
        yLabel: "基因型频率",
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      ch.setScales([0, 1], [0, 1]).axes();

      var gAA = [], gAa = [], gaa = [], elig = [];
      for (var i = 0; i <= 100; i++) {
        var q = i / 100;
        var f = S.hwFreq(q);
        if (sel === 1) {
          var s = S.hwSelected(q);
          gAA.push({ x: q, y: 0 });
          gAa.push({ x: q, y: s.Aa });
          gaa.push({ x: q, y: s.aa });
          elig.push({ x: q, y: s.eligible });
        } else {
          gAA.push({ x: q, y: f.AA });
          gAa.push({ x: q, y: f.Aa });
          gaa.push({ x: q, y: f.aa });
        }
      }

      if (sel === 1) {
        ch.line(elig, { color: "var(--series-5)", width: 1.6, dash: "4 4", opacity: 0.8 });
      }
      ch.line(gAA, { color: "var(--series-1)", width: 2.4 });
      ch.line(gAa, { color: "var(--series-2)", width: 2.4 });
      ch.line(gaa, { color: "var(--series-3)", width: 2.4 });

      var f0 = S.hwFreq(p);
      var s0 = S.hwSelected(p);
      ch.vline(p, { color: "var(--ink-3)", dash: "3 3" });
      ch.dots([{ x: p, y: sel === 1 ? 0 : f0.AA }], { color: "var(--series-1)", r: 4, ring: true });
      ch.dots([{ x: p, y: sel === 1 ? s0.Aa : f0.Aa }], { color: "var(--series-2)", r: 4, ring: true });
      ch.dots([{ x: p, y: sel === 1 ? s0.aa : f0.aa }], { color: "var(--series-3)", r: 4, ring: true });

      var msg = "<b>p = " + p.toFixed(2) + "</b>：";
      if (sel === 0) {
        msg += "AA = <b>" + f0.AA.toFixed(4) + "</b>，Aa = <b>" + f0.Aa.toFixed(4) +
          "</b>，aa = <b>" + f0.aa.toFixed(4) + "</b>。三者之和 " +
          (f0.AA + f0.Aa + f0.aa).toFixed(4) + "。";
        msg += "<br>杂合子在 p = 0.5 处最大（0.5）；两个纯合子各自最大可到 1。";
        msg += "<br>式 (25.4) 说：若 a 对疾病显性，入组者只剩 " +
          (100 * s0.eligible).toFixed(1) + "%，其中 Aa 占 " +
          (100 * s0.Aa).toFixed(1) + "%（H–W 下只有 " + (100 * f0.Aa).toFixed(1) + "%）。";
      } else {
        msg += "入组比例 = <b>" + s0.eligible.toFixed(4) + "</b>（= 1 − p²），";
        msg += "Aa = <b>" + s0.Aa.toFixed(4) + "</b>，aa = <b>" + s0.aa.toFixed(4) + "</b>。";
        msg += "<br>与 H–W 相比，杂合子被抬高了 <b>" +
          (100 * (s0.Aa - f0.Aa)).toFixed(2) + " 个百分点</b>。";
        msg += "<br>p 越大抬得越多：p = 0.9 时 Aa 占到 94.7%。";
      }
      read.innerHTML = msg;
    }

    pEl.addEventListener("input", draw);
    selEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **作者观点**：H–W 平衡「严格说来只适用于无限大、完全混合、随机交配且无进化选择的群体」。Senn 紧接着说（印刷页 545）：「存在这样一些理由，可使临床试验中的患者并不表现出 H–W 平衡」。25.6 节会把这条理由算成一个具体数字。

---

## 25.2　议题 1：「多数治疗只对少数患者有效」

### 25.2.1　这句话的问题不在遗传学，在统计

这个说法屡被提出（Smith 2003）。Senn 的回应不是「遗传变异不存在」，而是：「它或许真或许假，但对许多治疗与疾病而言，我们压根就**无从知道**它是真是假。」

为什么无从知道？他把证据分成两类：

**第一类：已被证实的基因-治疗交互作用。** 确有一些。但 Senn 说，据他所知多数是**药代动力学**的，不是药效动力学的。细胞色素 P450 2D6 参与许多药物的代谢，也确实有许多遗传变异（Mayor 2007；Nebert 1999）；影响药物代谢的遗传因素至少自 1970 年代初就被怀疑（Cascorbi 1970）。但——

> 「证明某些药物的消除存在遗传交互作用，仍远不等于证明遗传变异**一般而言**是一种重要的治疗效应修饰因子。」

这句话是本章的第一个方法论支点：**个例的存在不构成普遍性的证据**。逻辑上这是显然的，但在药物遗传学的宣传语境里，一个 CYP2D6 的例子会被当成整个纲领的证明。

**第二类：患者层面的应答变异是否可重复。** 这一类的证据更糟。Senn 用三张表把它讲透了。

### 25.2.2　表 25.1、25.2、25.3：同样的边缘，三个不同的故事

设想一项**两次交叉试验**的系列，同一批患者参加两次。每次试验里，患者既接受活性治疗也接受安慰剂，所以「应答」可以在每次试验中**以对照的方式**估计。判定依据是：活性治疗下的结局 vs 安慰剂下的结局。

**表 25.1（情形 1：应答完全可重复）**

| 第一次 \ 第二次 | 应答 | 未应答 | 合计 |
|---|---|---|---|
| 应答 | 24 | 0 | 24 |
| 未应答 | 0 | 8 | 8 |
| 合计 | 24 | 8 | 32 |

**表 25.2（情形 2：应答与第一次完全无关）**

| 第一次 \ 第二次 | 应答 | 未应答 | 合计 |
|---|---|---|---|
| 应答 | 18 | 6 | 24 |
| 未应答 | 6 | 2 | 8 |
| 合计 | 24 | 8 | 32 |

**表 25.3（只做了一次交叉试验）**

| 第一次 \ 第二次 | 应答 | 未应答 | 合计 |
|---|---|---|---|
| 应答 | ? | ? | 24 |
| 未应答 | ? | ? | 8 |
| 合计 | 32 | | |

表 25.3 的「?」是关键：**它同时适用于情形 1 和情形 2。** 你观测到 24 个应答者、8 个非应答者，然后你就卡住了——你不知道这 24 人明年还是不是应答者。

Senn 的总结（印刷页 548）：「表 25.1 给出了支持患者-治疗交互作用的证据，表 25.2 给出了反对它的证据，而表 25.3 关于它恰恰什么也没有说。」

用一致性统计量把这层意思量化：

| 表 | 观察一致率 | 偶然一致率 | $\kappa$ |
|---|---|---|---|
| 25.1 | 1.0000 | 0.6250 | **1.0000** |
| 25.2 | 0.6250 | 0.6250 | **0.0000** |

两行的边缘完全相同（24/8），但 $\kappa$ 一个为 1、一个为 0。**这就是「可识别性」的全部内容**：数据里有没有能区分这两个模型的信息，与这两个模型各自有多合理，是两回事。

表 25.2 的 McNemar 精确检验（不一致格 6 对 6）给出 $p=1.0000$——完全不显著，正是「两次应答毫无关联」的意思。

> **教学补充**：为什么是 McNemar 而不是普通卡方？因为这里问的是**边缘对称性**——「第一次的应答率是否等于第二次」。McNemar 只看不一致格（6 与 6），因为一致格对「边缘是否相等」不提供信息。这与本章 25.9 节问「两种剂量谁更容易引起应答」是同一个问题。**但 McNemar 回答不了「两次应答是否相关」**——那是另一个问题，见 25.4 节的福莫特罗例子。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.2　表 25.1–25.3 的重算：同一条边缘分布，两个 $\kappa$</p>
    <p class="viz-sub">固定边缘为 24/8，只改「两次都应答」的人数。表 25.1 对应 24，表 25.2 对应 18。中间的任何整数都是一个可能的、同样符合边缘数据的真实世界。原书表 25.1–25.3。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-both">两次都应答的人数 <output id="ch25-both-out">24</output></label>
        <input type="range" id="ch25-both" min="16" max="24" step="1" value="24">
      </div>
    </div>
    <div id="fig-ch25-kappa"></div>
    <div class="viz-readout prose" id="read-ch25-kappa"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>一致格（both / neither）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>不一致格</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-kappa");
    var read = document.getElementById("read-ch25-kappa");
    var bEl = document.getElementById("ch25-both");
    var bOut = document.getElementById("ch25-both-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var both = +bEl.value;
      var off = 24 - both;          // 第一次应答、第二次未应答
      var neither = 8 - off;        // 两次都未应答
      var N = 32;
      bOut.textContent = both;

      var ch = new S.Chart(host, {
        height: 300,
        xLabel: "四格：both / 只第一次 / 只第二次 / neither",
        yLabel: "人数",
        xDomain: [-0.6, 3.6], yDomain: [0, 26],
        xTicks: 4, yTicks: 5,
        xTickValues: [0, 1, 2, 3],
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      ch.setScales([-0.6, 3.6], [0, 26]).axes();

      var vals = [both, off, off, neither];
      var names = ["both", "只第一次", "只第二次", "neither"];
      for (var i = 0; i < 4; i++) {
        var col = (i === 0 || i === 3) ? "var(--series-2)" : "var(--series-4)";
        ch.rect(i - 0.32, 0, 0.64, vals[i], { color: col, opacity: 0.85 });
        ch.label(i, vals[i], String(vals[i]), { anchor: "middle", dy: -6, color: "var(--ink-2)" });
        ch.label(i, 0, names[i], { anchor: "middle", dy: 18, color: "var(--ink-3)" });
      }

      var po = (both + neither) / N;
      var pe = (24 * 24 + 8 * 8) / (N * N);
      var kappa = (po - pe) / (1 - pe);
      var joint = both / N;
      var indep = (24 / N) * (24 / N);
      var mcnP = Math.min(1, 2 * binomTailExact(off, 2 * off, 0.5));

      var msg = "both = <b>" + both + "</b>，只第一次 = <b>" + off + "</b>，只第二次 = <b>" +
        off + "</b>，neither = <b>" + neither + "</b>。";
      msg += "<br>观察一致率 = <b>" + po.toFixed(4) + "</b>，偶然一致率 = <b>" +
        pe.toFixed(4) + "</b>，$\\kappa$ = <b>" + kappa.toFixed(4) + "</b>。";
      msg += "<br>两次应答的联合概率 = <b>" + joint.toFixed(4) +
        "</b>；若独立应为 <b>" + indep.toFixed(4) + "</b>。";
      if (off === 0) {
        msg += "<br><b>这就是表 25.1</b>：完全可重复，$\\kappa=1$。";
      } else if (both === 18) {
        msg += "<br><b>这就是表 25.2</b>：联合概率恰等于独立时的值，$\\kappa=0$。";
      } else {
        msg += "<br>边缘完全没变，但 $\\kappa$ 已经落到 " + kappa.toFixed(3) +
          "——数据分不开「稳定偏好」与「随机波动」。";
      }
      read.innerHTML = msg;
    }

    // 二项尾概率的精确实现（避免依赖内部函数名）
    function binomTailExact(k, n, p) {
      var s = 0;
      for (var i = 0; i <= k; i++) {
        s += Math.exp(logChoose(n, i) + i * Math.log(p) + (n - i) * Math.log(1 - p));
      }
      return s;
    }
    function logChoose(n, k) {
      var s = 0;
      for (var i = 1; i <= k; i++) s += Math.log(n - k + i) - Math.log(i);
      return s;
    }

    bEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 25.2.3　为什么「显然」的东西会难住人

Senn 说（印刷页 548）：「在我看来，这一切都极其显然。」然后他解释为什么显然：

> 「一个人很难修完统计学教育而不碰到双向方差分析，不继而学到那桩起初令人费解的事实：**除非有重复，否则虽然能拟合行效应与列效应，却不能拟合它们的交互作用。**」

他记得这是本科一年级的内容，并把功劳归给 Freund 那本书的第 409–412 页。

**重复是检测交互作用的钥匙**。但 Senn 马上加了一个限定：这里说的重复是**反复的随机分配**，不是同一段观测期内的反复测量。这个区分很重要——一个患者吃一次药测五次，不构成五次独立重复。

而现实是：交叉试验本来就稀少，「重复的交叉试验更是稀罕得像母鸡的牙齿」。

于是随机变异就填满了这个空白。Senn 列了两类「随机变异造的奇景」：

- **各中心之间的古怪格局**（第 14 讲；Senn & Harrell 1997；Senn & Hildebrand 1991）；
- **同一患者各治疗时段之间的古怪格局**（第 2、17、18 讲；Araujo 2016；Senn 1998；Senn 2003b）。

结论：「除非我们审慎计算，否则很容易把纯粹的噪声误认为信号。」

> **作者观点**：这句「不仅这一特定的论点屡屡把试验者难住，连他们的统计学合作者也不能免俗」是本章语气最尖的一处。Senn 在这里批评的不是外行，是同行。

### 25.2.4　福莫特罗的例子：一张图能说明多少

Senn 举了一个具体例子（Senn et al. 1997）：比较福莫特罗两种制剂（「ISF」与「MTA」），每种三个剂量，加安慰剂共七种治疗。复杂的不完全区组交叉设计，每位患者接受七种中的五种，共 21 个顺序。

图 25.3 只看其中 71 位患者：他们在不同场合既用过 ISF 的中间剂量（12 µg），也用过最高剂量（24 µg）。纵轴是 24 µg 下的应答，横轴是 12 µg 下的应答，度量是「FEV₁ 较基线改善的百分比」，应答标准是常用的、但颇为任意的 **15%**。

四象限（本讲复算，原书图 25.3）：

| | 12 µg 应答 | 12 µg 未应答 |
|---|---|---|
| **24 µg 应答** | 20 | 14 |
| **24 µg 未应答** | 8 | 29 |

合计 71。12 µg 应答率 0.3944，24 µg 应答率 0.4789。

Senn 的论证是药理学的：**患者对较低剂量比对较高剂量更易应答，这在药理上极不可能。** 所以那 8 位「只对 12 µg 应答」的人，更可能是测量误差、随时间的自然变异、以及「所选指标极为糟糕」的产物。

> **教学补充**：Senn 用了一个**先验**论证（药理学不可能），而不是统计论证。这是合理的，但值得把它和统计论证分开。统计上这张表说了两件不同的事，必须分开问：
>
> **问题一（边缘对称性）**：两种剂量的应答率是否相同？McNemar 精确检验，14 对 8，$p=0.2863$。**不显著。** 所以「14 比 8 多」本身就在噪声范围内。
>
> **问题二（关联性）**：同一位患者在两种剂量下的应答是否相关？优势比 $(20\times29)/(14\times8)=5.18$，Fisher 精确检验 $p=0.0017$。**极显著。**
>
> 两个结论不矛盾，合起来才是这张图真正说的话：**患者之间存在真实的异质性**（问题二），**但剂量的方向说不清**（问题一）。Senn 只讲了前者的一半和后者的一半，因为他关心的是「别把 8 这个数字当偏好」。
>
> 还有一个量级问题：若不一致格按 14:8 的比例放大，要 **66 个不一致对**（约 3 倍规模）才把 McNemar 压到 5% 以下。而这张图只有 22 个不一致对。**它比看起来能说明的要少。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.3　图 25.3 的重画：两个问题，两个 P 值</p>
    <p class="viz-sub">拖动滑块放大样本量（保持 20:14:8:29 的比例）。McNemar 问「两种剂量的应答率是否相同」，Fisher 问「同一位患者的两次应答是否相关」。前者要三倍规模才显著，后者一开始就显著。原书图 25.3 的格值，按比例放大为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-scale">样本放大倍数 <output id="ch25-scale-out">1</output></label>
        <input type="range" id="ch25-scale" min="1" max="4" step="0.25" value="1">
      </div>
    </div>
    <div id="fig-ch25-quad"></div>
    <div class="viz-readout prose" id="read-ch25-quad"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>both</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>24 µg only</span>
      <span class="item"><span class="swatch" style="background:var(--series-6)"></span>12 µg only</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>neither</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-quad");
    var read = document.getElementById("read-ch25-quad");
    var sEl = document.getElementById("ch25-scale");
    var sOut = document.getElementById("ch25-scale-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;
    var BASE = [20, 14, 8, 29];

    function draw() {
      var k = +sEl.value;
      sOut.textContent = k.toFixed(2);
      var q = BASE.map(function (v) { return Math.round(v * k); });
      var both = q[0], only24 = q[1], only12 = q[2], neither = q[3];
      var N = both + only24 + only12 + neither;

      var ch = new S.Chart(host, {
        height: 300,
        xLabel: "四象限（按比例放大后）",
        yLabel: "人数",
        xDomain: [-0.6, 3.6], yDomain: [0, Math.max(30, both * 1.25)],
        xTicks: 4, yTicks: 5,
        xTickValues: [0, 1, 2, 3],
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      ch.setScales([-0.6, 3.6], [0, Math.max(30, both * 1.25)]).axes();

      var vals = [both, only24, only12, neither];
      var cols = ["var(--series-1)", "var(--series-4)", "var(--series-6)", "var(--series-3)"];
      var names = ["both", "24 only", "12 only", "neither"];
      for (var i = 0; i < 4; i++) {
        ch.rect(i - 0.32, 0, 0.64, vals[i], { color: cols[i], opacity: 0.85 });
        ch.label(i, vals[i], String(vals[i]), { anchor: "middle", dy: -6, color: "var(--ink-2)" });
        ch.label(i, 0, names[i], { anchor: "middle", dy: 18, color: "var(--ink-3)" });
      }

      var mcnP = Math.min(1, 2 * binomTail(Math.min(only24, only12), only24 + only12, 0.5));
      var fisherP = fisherExact(both, only24, only12, neither);

      var msg = "N = <b>" + N + "</b>。McNemar（边缘对称性）：b = " + only24 + "，c = " +
        only12 + "，$p$ = <b>" + mcnP.toFixed(4) + "</b>。";
      msg += "<br>Fisher（关联性）：优势比 = <b>" +
        ((both * neither) / (only24 * only12)).toFixed(3) +
        "</b>，$p$ = <b>" + fisherP.toFixed(6) + "</b>。";
      msg += "<br>";
      if (mcnP < 0.05) {
        msg += "到这个规模，<b>两个检验都显著了</b>。但注意：McNemar 显著只说明「24 µg 应答率更高」，";
        msg += "它仍然不说明那 8 位「只对 12 µg 应答」的人有稳定的偏好。";
      } else {
        msg += "McNemar 仍不显著 —— 需要约 3 倍规模（66 个不一致对）才压到 5% 以下。";
      }
      read.innerHTML = msg;
    }

    function binomTail(k, n, p) {
      if (n === 0) return 1;
      var s = 0;
      for (var i = 0; i <= k; i++) {
        s += Math.exp(logChoose(n, i) + i * Math.log(p) + (n - i) * Math.log(1 - p));
      }
      return s;
    }
    function logChoose(n, k) {
      var s = 0;
      for (var i = 1; i <= k; i++) s += Math.log(n - k + i) - Math.log(i);
      return s;
    }
    // 2x2 Fisher 精确检验（双侧，按概率求和）
    function fisherExact(a, b, c, d) {
      var r1 = a + b, r2 = c + d, c1 = a + c, n = a + b + c + d;
      var obs = hyper(a);
      var p = 0;
      var lo = Math.max(0, c1 - r2), hi = Math.min(r1, c1);
      for (var x = lo; x <= hi; x++) {
        var px = hyper(x);
        if (px <= obs * (1 + 1e-7)) p += px;
      }
      return Math.min(1, p);
      function hyper(x) {
        return Math.exp(logChoose(r1, x) + logChoose(r2, c1 - x) - logChoose(n, c1));
      }
    }

    sEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这一节的真正教训不是「福莫特罗那张图有问题」**，而是：一张两变量的散点图，同时承载了「异质性」与「剂量效应」两个问题，而它们需要两个不同的检验、可能有完全相反的答案。Senn 只讨论了其中一个，因为他的目标是把「8」这个数字从「患者偏好」的宝座上拉下来。

---

## 25.3　可识别性：表 25.4 与表 25.5

### 25.3.1　四类变异来源

表 25.4 是对临床试验中所见变异来源的一个粗略分类（基于 Senn 2001 的表 1）：

| 标记 | 来源 | 描述 |
|---|---|---|
| **A** | 治疗间 | 全部随机化（因而是全部患者）上的平均治疗差异。「真实」平均差异。 |
| **B** | 患者间 | 患者之间的平均差异（在两种治疗上平均）。 |
| **C** | 患者-治疗交互作用 | 治疗差异在患者之间**不同**的程度。等价说法：同一治疗下患者之间的差异，取决于所给的是哪种治疗。这一来源**同时反映基因-治疗交互作用与患者当前及过去环境/病史造成的交互作用**。 |
| **D** | 患者内误差 | 同一患者在不同治疗时段之间表现出的变异。 |

> **教学补充**：C 的定义里那句「等价说法」值得停一下。「治疗差异因人而异」与「患者差异因治疗而异」是同一件事的两种说法——这正是交互作用的对称性。Senn 用两种说法并列，是因为读者往往只接受其中一种直觉。

**C 与 D 的区别是本章的枢纽**：

- **C** 是真实的、稳定的患者异质性（基因、环境、病史）；
- **D** 是同一患者在同一治疗下重复测量也会不同的那部分（测量误差、自然波动）。

问题在于：**一次交叉试验里，C 与 D 混在同一个残差里，分不开。**

### 25.3.2　三种设计各自能识别什么

表 25.5（同样取自 Senn 2001）：

| 试验类型 | 描述 | 可识别的效应 | 误差项 |
|---|---|---|---|
| 平行组 | 每位患者接受一种治疗 | A | B + C + D |
| 交叉 | 每位患者在一个时段接受每种治疗 | A 与 B | C + D |
| 重复交叉（n-of-1 序列） | 每位患者至少在**两个**时段接受每种治疗 | A 与 B 与 C | D |

读法：

- **平行组**连 B 都分不出来——患者间的差异直接进了误差项。这就是为什么平行组试验的效能低：它把整个 B 当噪声。
- **交叉**把 B 消掉了（每位患者自身对照），但 C 与 D 仍然混在一起。
- **重复交叉**才能把 C 从 D 里剥出来——**因为同一位患者接受了两次同样的治疗，所以有了患者层面的重复**。

Senn 的推论（印刷页 550）：「大多数临床试验都是平行组试验。因此，我重申自己在第 25.2.1 节提出的主张：**我们根本不知道临床试验中所见的大部分变异是否源于遗传，因为我们还没有做过用以检验这一主张的研究。**」

> **作者观点**：这是全章最强的一句，也是被引最多的一句。注意它的逻辑形式：不是「遗传变异不重要」，而是「我们没做能回答这个问题的研究」。这是一个关于**证据基础**的主张，不是一个关于**生物学**的主张。

### 25.3.3　$t\ge 3$ 时的部分识别

Senn 加了一个技术性提醒（印刷页 550），值得完整推导一遍。

在 $n$ 位患者、$t$ 种治疗、$t$ 个周期的交叉试验里，总自由度 $nt-1$ 分解为：

- 患者：$n-1$
- 治疗：$t-1$
- 周期：$t-1$
- **残差**：$nt-1-(n-1)-2(t-1)=nt-n-2t+2=(t-1)(n-2)$

于是：

| $t$ | 残差自由度 | 与患者数 $n$ 比较 |
|---|---|---|
| 2 | $n-2$ | 永远少 2 |
| 3 | $2(n-2)$ | $n>4$ 时超过 |
| 4 | $3(n-2)$ | $n>3$ 时超过 |
| 5 | $4(n-2)$ | $n>8/3$ 时超过 |

**当 $t\ge 3$ 时，残差自由度超过患者人数。** Senn 说这意味着「部分识别是可能的」（Senn 2002；Senn & Hildebrand 1991）。

> **教学补充**：这句话容易被误读成「残差自由度多就是好事」。真正的意思是：残差里既有交互作用又有测量误差，两者的**参数个数**分别是「患者数」与「1」左右；当残差自由度多于患者数时，至少存在一个额外的约束，使得交互作用方差的某个成分可以被估出来。**但「完全识别仍需要患者-治疗组合的完全重复」**——Senn 在同一段末尾明确说了这一点。部分识别不是识别。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.4　三种设计能识别什么：C 与 D 的分界</p>
    <p class="viz-sub">拖动滑块改治疗数 $t$ 与患者数 $n$。柱高是残差自由度，虚线是患者数。$t=2$ 时残差永远少于患者数；$t\ge3$ 时反过来。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-t">治疗数 t <output id="ch25-t-out">2</output></label>
        <input type="range" id="ch25-t" min="2" max="6" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="ch25-n">患者数 n <output id="ch25-n-out">40</output></label>
        <input type="range" id="ch25-n" min="10" max="200" step="10" value="40">
      </div>
    </div>
    <div id="fig-ch25-df"></div>
    <div class="viz-readout prose" id="read-ch25-df"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>残差自由度</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>患者数 n</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-df");
    var read = document.getElementById("read-ch25-df");
    var tEl = document.getElementById("ch25-t");
    var tOut = document.getElementById("ch25-t-out");
    var nEl = document.getElementById("ch25-n");
    var nOut = document.getElementById("ch25-n-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var t = +tEl.value, n = +nEl.value;
      tOut.textContent = t;
      nOut.textContent = n;
      var df = S.crossoverResidDf(n, t);

      var ch = new S.Chart(host, {
        height: 300,
        xLabel: "设计（n = " + n + "，t = " + t + "）",
        yLabel: "自由度 / 人数",
        xDomain: [-0.6, 2.6], yDomain: [0, Math.max(df, n) * 1.25],
        xTicks: 3, yTicks: 5,
        xTickValues: [0, 1, 2],
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      ch.setScales([-0.6, 2.6], [0, Math.max(df, n) * 1.25]).axes();

      var vals = [n - 1, 2 * (t - 1), df];
      var cols = ["var(--series-1)", "var(--series-3)", "var(--series-2)"];
      var names = ["患者 n−1", "治疗+周期", "残差"];
      for (var i = 0; i < 3; i++) {
        ch.rect(i - 0.3, 0, 0.6, vals[i], { color: cols[i], opacity: 0.85 });
        ch.label(i, vals[i], String(vals[i]), { anchor: "middle", dy: -6, color: "var(--ink-2)" });
        ch.label(i, 0, names[i], { anchor: "middle", dy: 18, color: "var(--ink-3)" });
      }
      ch.hline(n, { color: "var(--series-4)", dash: "5 4", label: "患者数 " + n });

      var dfTxt = (t === 2)
        ? ("$n - 2 = " + df + "$，少于患者数 $n = " + n + "$")
        : ("$(t-1)(n-2) = " + df + "$，多于患者数 $n = " + n + "$");
      var msg = "$n = " + n + "$，$t = " + t + "$：总自由度 " + (n * t - 1) +
        " = 患者 " + (n - 1) + " + 治疗 " + (t - 1) + " + 周期 " + (t - 1) +
        " + 残差 <b>" + df + "</b>。";
      if (t === 2) {
        msg += "<br>残差 " + dfTxt + "。C 与 D <b>完全不可分</b>。";
      } else {
        msg += "<br>残差 " + dfTxt + "，<b>部分识别可能</b>。";
        msg += "<br>但「部分」只是说残差自由度够用；完全识别仍要求患者-治疗组合的完全重复。";
      }
      read.innerHTML = msg;
    }

    tEl.addEventListener("input", draw);
    nEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 25.4　交叉研究：为什么重复交叉是最强的设计

### 25.4.1　上界论证

Senn 在 25.2.3 节给出一个漂亮的论证（印刷页 551）：

> 「由于患者之间的差异远不止基因，**患者-治疗交互作用给出了基因-治疗交互作用的一个上界**（Senn 2001）。」

两层含义：

1. **向下**：若患者-治疗交互作用很小，那么基因-治疗交互作用更小（它是前者的一个成分）。此时再去找基因没有多大意义。
2. **向上**：虽然重复是检测交互作用的关键，但**不必在患者层面重复**。只要按某一基因座上的等位基因对把患者分组，就足以研究可能的基因-治疗交互作用。

**第 2 点是本章的转折点。** 它意味着：如果你做不了重复交叉试验，你还有一条退路——按基因型分组。这条退路的代价，就是 25.5 节要算的那笔方差账。

### 25.4.2　双生子研究的类比

Kalow 等人（1998, 1999）打了一个类比：双生子研究。心理学家用它研究心智特质的遗传力。

但 Senn 指出：「比双生子更完美的基因匹配是**患者自身**，而交叉试验正提供了这种匹配。」

这样一来，「同一位个体反复接受治疗时各次之间所出现的任何变异」就**不可能**源于遗传——因为基因组没变。这个变异就是表 25.5 里的 **D**。用它去判断 **C** 的重要性，就是重复交叉设计的全部逻辑。

> **教学补充**：这个类比有一个 Senn 没明说的裂缝。双生子研究能估计「遗传力」，是因为同卵双生子共享**全部**基因组，而异卵共享一半。交叉试验里患者与自身共享全部基因组，所以它能**排除**遗传对 D 的贡献——但它不能**分解** C 里遗传占多少、环境占多少。Senn 在下一段自己承认了这一点：「缺点在于，C 反映的是试验中整个基因组与治疗之间的交互作用（以及伴随患者的其他非遗传交互作用）。」

### 25.4.3　图 25.4：两周期设计

图 25.4 展示两项（模拟的）重复安慰剂对照交叉试验：哮喘患者用支气管扩张剂，指标是治疗后 12 小时 FEV₁（L），200 位患者。

设计：每位患者在四个独立期接受治疗，随机分到四种顺序之一：**PBPB、BPBP、PBBP、BPPB**（P = 安慰剂，B = 支气管扩张剂）。于是每位患者在第 1、2 期（周期 1）与第 3、4 期（周期 2）各接受一次每种治疗，得到两个配对估计。

图把**周期 2 的差异对周期 1 的差异**作图。按「差异 ≥ 0.2 L」分应答/不应答：

- `+`：两次都应答
- `o`：两次都不应答
- `×`：一次应答、一次不应答

两种情形：

- **情形 1**：第一周期的应答对第二周期**有很强的预测性**（原书图注 ρ = 0.90）；
- **情形 2**：**毫无预测性**（ρ = 0.02）。

关键句（图注）：「x 轴上的刻度表示若只实施单周期的经典交叉设计你所能观察到的结果，而这不足以区分这两种情形。」

> **教学补充**：这句话值得展开。单周期设计只能看到 x 轴上的一条边缘分布——「应答率 60%」。两种情形的边缘分布**完全相同**，所以单周期设计原理上分不开它们。图下方那排刻度线就是这个意思：你看到的是投影，不是联合分布。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.5　图 25.4 的重新绘制：两周期差异的相关</p>
    <p class="viz-sub">每位患者有真实效应 $e\sim N(\mu,\tau^2)$，两周期各加测量误差。相关系数 $\rho=\tau^2/(\tau^2+\sigma^2)$。滑块改 $\rho$：边缘应答率保持在同一水平，只有四象限的形状在变。教学模拟（种子固定），非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-rho">周期间相关 ρ <output id="ch25-rho-out">0.90</output></label>
        <input type="range" id="ch25-rho" min="0" max="0.95" step="0.01" value="0.90">
      </div>
      <div class="ctl">
        <label for="ch25-thr">应答阈值（L） <output id="ch25-thr-out">0.20</output></label>
        <input type="range" id="ch25-thr" min="0.05" max="0.50" step="0.05" value="0.20">
      </div>
    </div>
    <div id="fig-ch25-cyc"></div>
    <div class="viz-readout prose" id="read-ch25-cyc"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>两次都应答</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>两次都不应答</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>一次应答一次不应答</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-cyc");
    var read = document.getElementById("read-ch25-cyc");
    var rEl = document.getElementById("ch25-rho");
    var rOut = document.getElementById("ch25-rho-out");
    var tEl = document.getElementById("ch25-thr");
    var tOut = document.getElementById("ch25-thr-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    var SIGMA = 0.20, NPAT = 200, TARGET_Z = 0.30;

    function draw() {
      var rho = +rEl.value;
      var thr = +tEl.value;
      rOut.textContent = rho.toFixed(2);
      tOut.textContent = thr.toFixed(2);

      var tau = S.tauFromRho(Math.max(rho, 0.0001), SIGMA);
      var mu = thr + TARGET_Z * Math.sqrt(tau * tau + SIGMA * SIGMA);
      var rng = S.mulberry32(2525);
      var pts = S.repeatCrossover(rng, NPAT, mu, tau, SIGMA);

      var lim = 1.4;
      var ch = new S.Chart(host, {
        height: 340,
        xLabel: "周期 1 的差异（支气管扩张剂 − 安慰剂，L）",
        yLabel: "周期 2 的差异（L）",
        xDomain: [-lim, lim], yDomain: [-lim, lim],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      ch.setScales([-lim, lim], [-lim, lim]).axes();

      ch.vline(thr, { color: "var(--ink-3)", dash: "4 4" });
      ch.hline(thr, { color: "var(--ink-3)", dash: "4 4" });

      var both = [], neither = [], mixed = [];
      var n1 = 0, n2 = 0, nBoth = 0;
      for (var i = 0; i < pts.length; i++) {
        var r1 = pts[i].y1 >= thr, r2 = pts[i].y2 >= thr;
        if (r1) n1++;
        if (r2) n2++;
        if (r1 && r2) { both.push(pts[i]); nBoth++; }
        else if (!r1 && !r2) neither.push(pts[i]);
        else mixed.push(pts[i]);
      }
      ch.dots(mixed, { color: "var(--series-4)", r: 3.2, ring: false });
      ch.dots(neither, { color: "var(--series-3)", r: 3.2, ring: false });
      ch.dots(both, { color: "var(--series-1)", r: 3.2, ring: false });

      var jp = nBoth / NPAT;
      var ip = (n1 / NPAT) * (n2 / NPAT);
      var kappa = (jp - ip) / (1 - ip);
      var r = corr(pts);

      var msg = "$\\rho$ = <b>" + rho.toFixed(2) + "</b>（模拟相关 " + r.toFixed(3) + "）：";
      msg += "两次都应答 <b>" + both.length + "</b>，两次都不 <b>" + neither.length +
        "</b>，混合 <b>" + mixed.length + "</b>。";
      msg += "<br>联合概率 <b>" + jp.toFixed(4) + "</b>；若独立应为 <b>" + ip.toFixed(4) + "</b>。";
      msg += " $\\kappa$ = <b>" + kappa.toFixed(3) + "</b>。";
      msg += "<br>阈值 " + thr.toFixed(2) + " L：两期应答率分别是 " +
        (100 * n1 / NPAT).toFixed(1) + "% 与 " + (100 * n2 / NPAT).toFixed(1) +
        "%——单看任一期，你都看不出 $\\rho$ 是多少。";
      read.innerHTML = msg;
    }

    function corr(pts) {
      var n = pts.length, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
      for (var i = 0; i < n; i++) {
        sx += pts[i].y1; sy += pts[i].y2;
        sxx += pts[i].y1 * pts[i].y1; syy += pts[i].y2 * pts[i].y2;
        sxy += pts[i].y1 * pts[i].y2;
      }
      var cov = sxy / n - (sx / n) * (sy / n);
      var vx = sxx / n - (sx / n) * (sx / n);
      var vy = syy / n - (sy / n) * (sy / n);
      return cov / Math.sqrt(vx * vy);
    }

    rEl.addEventListener("input", draw);
    tEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 25.4.4　重复交叉的代价

Senn 说得清楚（印刷页 552）：全基因组匹配既有优点也有缺点。

- **优点**：残余变异 D 已被彻底剔除任何基因-治疗交互作用。
- **缺点**：C 反映的是试验中**整个基因组**与治疗之间的交互作用，以及伴随患者的其他非遗传交互作用。

「显然，这意味着即便已确认存在患者-治疗交互作用，我们仍然面临这样的任务：找出究竟是哪些基因（如果有的话）在起作用，或至少找出应答的可靠标志物。」

所以重复交叉设计提供的是**一个强有力的综合检验**（omnibus test）。Senn 说这可以极为有用：若运用得当，许多不合适的适应证-治疗组合可以免于进入进一步研究。

> **教学补充**：注意这里的逻辑是「**排除**」而不是「**发现**」。综合检验的价值在于筛掉，不在于定位。这与第 10 讲的多重性问题是同一个结构：整体检验显著只说明「某处有信号」，不说明「信号在哪」。

### 25.4.5　当交叉不可行时

Senn 承认：「许多治疗并不适合通过交叉试验来研究。」

那时「就几乎没有别的选择，只能考察按基因型所作的患者分组」。也就是说，**由于患者层面的重复不可能，就必须在基因型分组这一层面实现重复**。

这句话里有一个容易滑过去的让步：基因型分组的「重复」是**把不同的人当成重复**。而不同的人除了基因型不同，还在无数其他方面不同。所以这种重复比患者自身的重复弱得多——这正是下一节要算的账。

---

## 25.5　基因型分值与表型应答

### 25.5.1　基本估计量

本节讨论适用于平行组也适用于交叉。为了不被两组带来的复杂性分神，Senn 设定（印刷页 553）：

- 两周期交叉，活性 vs 安慰剂，完全随机顺序；
- 假定周期效应与携带效应可忽略；
- 为每位患者算出活性与安慰剂之差，记作 $Y$。

这就是他在别处所称的**基本估计量进路**（basic estimator approach，Senn 2002）。

患者按基因型分组后，问题变成：**治疗效应是否因基因型而异？**

### 25.5.2　两个要处理的问题

**第一个是熟悉的**：基本统计框架的选择——误差-链接函数的组合。二元结局用 Bernoulli + logit；连续结局用正态 + 恒等链接。本节其余部分假定后者。

**第二个是本章特有的**：「我们需要判定表型应答究竟是显性、隐性，抑或介于两者之间。」（印刷页 553）

Senn 指出这与第 20 讲的**剂量转换量**问题密切相关。基因型分值 $0,1,2$ 就是「剂量」，问题是我们该用哪个剂量尺度。

### 25.5.3　表 25.6：六种对比

设某基因座有 $A$、$a$ 两个等位基因，三种基因型各 $n$ 位患者（共 $3n$）。这个 $1/3,1/3,1/3$ 的分配在 H–W 下「相当不可能」（$p=0.5$ 时是 $1/4,1/2,1/4$），但在某个具体试验里可能，而且使讨论更容易。基因型频率的问题留到 25.6 节。

三个组的平均应答记为 $\bar Y_0,\bar Y_1,\bar Y_2$（对应 $AA,Aa,aa$）。表 25.6 给出各种对比的权重：

| 对比 | $AA$ | $Aa$ | $aa$ | 方差乘子 |
|---|---|---|---|---|
| 线性 | $-1$ | $0$ | $1$ | 2 |
| 二次 | $-1$ | $2$ | $-1$ | 6 |
| 显性 | $-2$ | $1$ | $1$ | 6 |
| 隐于 $a$ 内 | $0$ | $-1$ | $1$ | 2 |
| 隐性 | $-1$ | $-1$ | $2$ | 6 |
| 隐于 $A$ 内 | $-1$ | $1$ | $0$ | 2 |

每个对比的权重和都是 0（真正的对比必须如此）。方差乘子是 $\sum w_i^2$，因为

$$\mathrm{Var}\Big(\sum_i w_i\bar Y_i\Big)=\frac{\sigma^2}{n}\sum_i w_i^2$$

（三组人数都是 $n$ 时）。

**这些对比配成三对正交对**：线性与二次、显性与「隐于 $a$ 内」、隐性与「隐于 $A$ 内」。Senn 说：「就任何这样一对对比而言，其中第一个天生就比第二个更可能受人关注。」

### 25.5.4　式 (25.2)：加权平方对比之和 = 组间平方和

Senn 的推导（印刷页 554）：把两个对比各自平方，按方差乘子**反向加权**再相加：

$$\frac{(\bar Y_2-\bar Y_0)^2}{2}+\frac{(2\bar Y_1-\bar Y_0-\bar Y_2)^2}{6}$$

$$=\frac{2}{3}\Big(\bar Y_0^2+\bar Y_1^2+\bar Y_2^2-\bar Y_0\bar Y_1-\bar Y_0\bar Y_2-\bar Y_1\bar Y_2\Big) \tag{25.2}$$

$$=\sum_{i=0}^{2}\bar Y_i^2-\frac{\Big(\sum_{i=0}^{2}\bar Y_i\Big)^2}{3}=\sum_{i=0}^{2}(\bar Y_i-\bar{\bar Y})^2$$

**这个恒等式不是巧合，是正交对比的性质**：两个正交的单位对比把三组的组间变异**完整分解**成两部分，所以它们的加权平方和等于组间平方和。

再除以 2 取平均（式 25.3）：

$$\frac{\sum_{i=0}^{2}(\bar Y_i-\bar{\bar Y})^2}{2} \tag{25.3}$$

这正是**组间均方**，也就是 $F$ 统计量的分子。

> **教学补充**：用一组具体数字验证。取 $\bar Y=(1.2,3.7,5.1)$：
>
> - 线性对比 $=5.1-1.2=3.9$，平方 $/2=7.605$
> - 二次对比 $=2(3.7)-1.2-5.1=1.1$，平方 $/6=0.20167$
> - 加权和 $=7.80667$
> - 组间平方和 $=\sum(\bar Y_i-3.3333)^2=4.5444+0.1344+3.1211=7.7999\ldots$
>
> 等等——这两个数**不相等**？差 0.0067。让我重算：$\bar Y$ 的均值是 $(1.2+3.7+5.1)/3=10/3=3.33333$。离差是 $-2.13333,0.36667,1.76667$。平方和 $=4.5511+0.1344+3.1211=7.80667$。**相等。** 上面第一次算错在 $4.5444$，应为 $4.5511$。
>
> 这个「先算错再纠正」的过程本身就是这个恒等式的一个用途：**它是算术的自检**。

### 25.5.5　图 25.5 与图 25.6：三种临界域

Senn 花了很长的篇幅讲这个（印刷页 555–556），理由是：「两对比这一做法不是好主意，在多数人看来似乎理所当然……但 F 检验与之密切相关、因而同样不是好主意，这一点对某些人而言或许不那么显然。」

先把数学摆清楚。

**图 25.5**：横轴线性对比，纵轴二次对比。画了两样东西：

- **一个圆**：半径 $\sqrt{\chi^2_{2,0.95}}=\sqrt{5.9915}=2.4477$。圆外面积恰为 5%。这是**联合检验**（自由度为 2 的卡方，或等价的 $F$）的临界域。
- **两条竖虚线**：$z=\pm1.96$。这是**只检验线性对比**（5% 水平）的临界域。

**图 25.6**：同样的圆，但虚线换成了 $z=\pm2.236$，且加了水平的两条。这是**两个对比各自单独检验、但把联合 Ⅰ 类错误控制在 5%** 的做法。

那个 2.236 是怎么来的？Senn 写（印刷页 555）：

$$0.05=1-(1-\alpha)^2\implies \alpha=1-\sqrt{1-0.05}\approx0.025$$

于是每个检验的双侧临界值是 $z_{1-\alpha/2}=\Phi^{-1}(1-0.01266)=2.2365$。（若按口语的 $\alpha=0.025$ 算，得 2.2414；图上的 2.236 用的是精确值。）

**三种做法的 Ⅰ 类错误**：

| 做法 | 临界值 | 实际 Ⅰ 类错误 |
|---|---|---|
| 只检验线性，5% | 1.96 | 0.0500 |
| 两个都检验，各 5% | 1.96 | **0.0975**（失控） |
| 两个都检验，各 2.53% | 2.236 | 0.0500 |
| 联合卡方检验，5% | 圆 2.4477 | 0.0500 |

**所以两张图不是矛盾的，是在比三样东西**：

- 图 25.5：单方向 5%（1.96）对 联合 5%（圆）；
- 图 25.6：两方向各 2.53%（方）对 联合 5%（同一个圆）。

> **教学补充**：两个临界域**面积相同**（都是 5%），但**形状不同**。方在坐标轴上更容易显著（一个对比很大、另一个为零）；圆在对角线上更容易显著（两个对比都中等大小）。所以「自由度为 2 的检验」与「两个自由度为 1 的检验」的差别，**不是谁更保守，而是它们各自偏好不同形状的备择假设**。Senn 没明说这一点，但这是理解图 25.5/25.6 的关键。

### 25.5.6　为什么 Senn 说两个都检验是坏主意

这是本节最重要的论证（印刷页 556）：

> 「我们并不指望二次对比会异于零，若线性对比不异于零。若不同纯合基因型之间没有差别，我们并不指望杂合基因型与两种纯合基因型平均值之间会有差别。」

用生物学语言说：**二次对比检验的是「杂合子偏离两个纯合子的中点」**。如果连两个纯合子之间都没差别，杂合子凭什么会偏离中点？

于是「两个对比都检验」这种做法，等于把一半的检验功效花在一个**先验上极不可能**的方向上。而且它不是「保守」——它是**低效**：同样 5% 的 Ⅰ 类错误，你把它摊到了一个几乎不会有信号的维度。

Senn 的结论：「换言之，我们本该改用的——而不是那两自由度的检验——是**仅基于线性对比的单自由度检验**。同样的论证也适用于另外两对对比。」

> **作者观点**：这是 Senn 反复出现的论证模式——**先验结构应该进入检验的设计，而不是事后解释**。第 9 讲（亚组）与第 20 讲（MCP-Mod）用的是同一个逻辑。

### 25.5.7　技术附录 25.A：线性对比权重的推导

Senn 把权重推导放在技术附录（印刷页 569）。他的做法：

**第一步**：把拷贝数除以 2，使分值为 $0,\frac12,1$。这样「线性斜率」就是从最低拷贝数到最高拷贝数的变化率，可与显性/隐性模型比较。记这个新分值为 $X$。

在 H–W 下（$a$ 的概率为 $p$）：

$$E[X]=p,\qquad \mathrm{Var}(X)=\frac{p(1-p)}{2} \tag{25.A.1}$$

**第二步**：回归 $Y$ 于 $X$ 的一般公式：

$$\hat\beta=\frac{\mathrm{cov}(X,Y)}{\mathrm{var}(X)}=\frac{\sum_i\theta_i(X_i-\bar X)Y_i}{\mathrm{var}(X)} \tag{25.A.2}$$

其中 $\theta_i$ 是第 $i$ 个 $(X_i,Y_i)$ 对出现的概率。

**第三步**：三种基因型给出三组 $(\theta_i,X_i)$，代入得权重：

$$w_{AA}=-2(1-p),\qquad w_{Aa}=2(1-2p),\qquad w_{aa}=2p \tag{25.A.4}$$

**验证**（$p=0.3$）：

- $E[X]=0.3$，$\mathrm{Var}(X)=0.3\times0.7/2=0.105$
- 逐项：$\theta=(0.49,0.42,0.09)$，$X=(0,0.5,1)$
- $w_{AA}=0.49\times(0-0.3)/0.105=-1.4$ ✓（$=-2\times0.7$）
- $w_{Aa}=0.42\times(0.5-0.3)/0.105=0.8$ ✓（$=2\times0.4$）
- $w_{aa}=0.09\times(1-0.3)/0.105=0.6$ ✓（$=2\times0.3$）

**第四步**：只有当 $p=\frac12$ 时，(25.A.4) 才退化为 $(-1,0,1)$。

**三个权重的行为**（图 25.7）：

- $w_{aa}$ 从 0 升到 2；
- $w_{AA}$ 从 $-2$ 升到 0；
- $w_{Aa}$ 从 2 **降到 $-2$**。

**为什么 $w_{Aa}$ 会变号？** Senn 的解释（印刷页 557）值得逐字读：

> 「尽管在适用线性对比的加法模型中，相对于 $A$ 而言 $a$ 所带来的更强表型应答是由纯合子 $aa$ 组给出的，但当 $a$ 的概率很低时，$Aa$ 比 $aa$ 常见得多，以致用 $Aa$ 组来度量 $a$ 相对于 $AA$ 的效应反倒有价值。然而，随着 $a$ 的频率上升并越过 0.5，不确定性较大的便是 $A$ 的效应，于是 $Aa$ 组的权重变为负值。在中点，即 $a$ 的概率为 0.5 处，用 $Aa$ 组便毫无意义。」

用一句话概括：**权重衡量的是「这一组携带了多少关于斜率的信息」，而不是「这一组携带了哪个等位基因」。** 当 $a$ 稀少时，$Aa$ 组是 $a$ 的主要载体；当 $a$ 常见时，$Aa$ 组反而成了 $A$ 的主要载体（因为 $aa$ 组几乎全是 $a$，不提供 $A$ 的信息）。

### 25.5.8　图 25.8：四种估计量的方差

对每种对比方案，可以算出估计量的方差。图 25.8 给出「$\sigma^2/N$ 要乘以多大因子」。

本讲复算（三组人数按 H–W 频率，$N$ 为总数）：

| $p(a)$ | 线性 | 显性 | 隐性 | 通用 |
|---|---|---|---|---|
| 0.2 | 12.500 | 4.340 | 26.042 | 26.562 |
| 0.3 | 9.524 | 4.002 | 12.210 | 13.152 |
| 0.4 | 8.333 | 4.340 | 7.440 | 9.028 |
| 0.5 | 8.000 | 5.333 | 5.333 | 8.000 |
| 0.6 | 8.333 | 7.440 | 4.340 | 9.028 |
| 0.7 | 9.524 | 12.210 | 4.002 | 13.152 |
| 0.8 | 12.500 | 26.042 | 4.340 | 26.563 |

**关键数字**：

- 隐性模型的最小乘子是 **4**，在 $p=1/\sqrt2=0.7071$ 处。理由 Senn 给了：此时 $p(aa)=p^2=1/2$，两个要比较的表型**同样常见**。
- 显性模型的最小乘子也是 **4**，在 $p=1-1/\sqrt2=0.2929$ 处（对称性论证）。
- 线性与通用对比的最小乘子都是 **8**，在 $p=0.5$ 处。此时线性解恰好不用杂合子组，所以两者相等。

**「通用」对比是什么？** 它是 $(-1,1)$——只用两个纯合子组，完全不用杂合子。Senn 说它「对这里所考虑的三种遗传模型——显性、隐性、加法——一律无偏」，因为它根本不利用杂合子组。而「正是那个令人头疼的问题——如何处置杂合子组——才决定了对比的选择；而若把这一环全然撇开不管，无偏估计便随之而来」。

**代价**（Senn 的原话）：「如图所示，这是有代价的：通用对比的方差总不小于其余三者中任何一个的方差。」

| $p(a)$ | 显性 | 隐性 | 通用 | 通用 / 该用的 |
|---|---|---|---|---|
| 0.2 | 4.340 | 26.042 | 26.562 | 6.12 |
| 0.3 | 4.002 | 12.210 | 13.152 | 3.29 |
| 0.5 | 5.333 | 5.333 | 8.000 | 1.50 |
| 0.7 | 12.210 | 4.002 | 13.152 | 3.29 |
| 0.8 | 26.042 | 4.340 | 26.563 | 6.12 |

**Senn 的结论**（印刷页 559）：「用来估计基因-治疗交互作用的对比，其方差很可能很高。所能达到的最低值是 $4/N$……不过请注意，图 25.8 的纵轴是**对数尺度**，情形可能比这糟糕得多。」

> **原书问题 #87**：这句话里有一个可核实的错误。图 25.8 的纵轴**不是**对数尺度。量一下 PDF 上刻度线的纵坐标：0、5、10、15、20、25 分别落在 372.4、316.4、260.3、204.3、148.3、92.2 点，间距 56.0、56.1、56.0、56.0、55.9——**等间距**。这张图是线性轴。
>
> 这不是无关紧要的排版问题：**正文的论证需要对数轴**。线性轴在 25 处截断，乘子从 26 涨到 1000 的过程在图上完全看不见；对数轴才能把「可以差得很远」画出来。图与文在这里互相拆台。
>
> 顺带核对：图上的曲线值与本节公式**逐点一致**（$p=0.5$ 处线性与通用都在 8，显性与隐性交于 5.33；$p=0.2$ 处约 12.5 / 4.34 / 26.0 / 26.6）。所以**数据是对的，只有轴标签的说明错了**。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.6　图 25.8 的重画：方差乘子与「选错模型」的代价</p>
    <p class="viz-sub">四种估计量的方差乘子随等位基因频率变化（原书图 25.8 的重新绘制）。本讲改用对数纵轴，以便看清尾部。滑块选 $p(a)$，读数给出「通用对比相对该用模型要多花多少样本量」。公式复算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-pa">等位基因 a 的频率 <output id="ch25-pa-out">0.30</output></label>
        <input type="range" id="ch25-pa" min="0.05" max="0.95" step="0.01" value="0.30">
      </div>
      <div class="ctl">
        <label for="ch25-ymode">纵轴 <output id="ch25-ymode-out">对数</output></label>
        <input type="range" id="ch25-ymode" min="0" max="1" step="1" value="0">
      </div>
    </div>
    <div id="fig-ch25-vm"></div>
    <div class="viz-readout prose" id="read-ch25-vm"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>显性</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>隐性</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>线性</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>通用</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-vm");
    var read = document.getElementById("read-ch25-vm");
    var pEl = document.getElementById("ch25-pa");
    var pOut = document.getElementById("ch25-pa-out");
    var yEl = document.getElementById("ch25-ymode");
    var yOut = document.getElementById("ch25-ymode-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var p = +pEl.value;
      var logMode = (+yEl.value) === 0;
      pOut.textContent = p.toFixed(2);
      yOut.textContent = logMode ? "对数" : "线性";

      var ch = new S.Chart(host, {
        height: 340,
        xLabel: "等位基因 a 的频率 p(a)",
        yLabel: logMode ? "方差乘子（对数）" : "方差乘子",
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: logMode
          ? function (v) { return Math.pow(10, v * 3).toFixed(0); }
          : function (v) { return (v * 60).toFixed(0); }
      });
      ch.setScales([0, 1], [0, 1]).axes();

      function mapY(v) {
        if (logMode) {
          var lv = Math.log10(Math.max(v, 1)) / 3;   // 1 -> 1000
          return Math.min(lv, 1);
        }
        return Math.min(v / 60, 1);
      }

      var models = [
        { key: "dominant", color: "var(--series-1)" },
        { key: "recessive", color: "var(--series-2)" },
        { key: "linear", color: "var(--series-3)" },
        { key: "universal", color: "var(--series-5)" }
      ];
      for (var m = 0; m < models.length; m++) {
        var pts = [];
        for (var i = 1; i <= 100; i++) {
          var q = i / 100;
          var v = S.varMultiplier(q, models[m].key);
          pts.push({ x: q, y: mapY(v) });
        }
        ch.line(pts, { color: models[m].color, width: 2.2 });
      }

      // 参考线
      ch.hline(mapY(4), { color: "var(--ink-3)", dash: "4 4", label: "4" });
      ch.vline(1 / Math.SQRT2, { color: "var(--ink-3)", dash: "3 3" });
      ch.vline(1 - 1 / Math.SQRT2, { color: "var(--ink-3)", dash: "3 3" });

      var v = {
        dom: S.varMultiplier(p, "dominant"),
        rec: S.varMultiplier(p, "recessive"),
        lin: S.varMultiplier(p, "linear"),
        uni: S.varMultiplier(p, "universal")
      };
      var best = Math.min(v.dom, v.rec);

      var msg = "$p(a)$ = <b>" + p.toFixed(2) + "</b>：显性 <b>" + v.dom.toFixed(2) +
        "</b>，隐性 <b>" + v.rec.toFixed(2) + "</b>，线性 <b>" + v.lin.toFixed(2) +
        "</b>，通用 <b>" + v.uni.toFixed(2) + "</b>。";
      msg += "<br>最优者 " + (v.dom < v.rec ? "显性" : "隐性") + " 的乘子 <b>" +
        best.toFixed(2) + "</b>；通用对比要多花 <b>" +
        (v.uni / best).toFixed(2) + " 倍</b>样本量。";
      if (logMode) {
        msg += "<br>纵轴取对数，才能同时看清 4 附近与 100 以上。";
        msg += "<br><b>原书图 25.8 声称是对数轴，实测是线性轴</b>（见正文问题 #87）。";
      } else {
        msg += "<br>线性纵轴在 25 处截断 —— 尾部全看不见。这正是原书那张图的样子。";
      }
      read.innerHTML = msg;
    }

    pEl.addEventListener("input", draw);
    yEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 25.6　药物遗传学研究的设计

### 25.6.1　H–W 平衡是默认，不是定律

25.5 节假定三组各 $n$ 人。25.6 节回到现实（印刷页 557）：除非采取措施，大型试验里患者的占比会遵循 H–W 平衡。

Senn 强调 H–W 的一个要求：**不存在选择**。

> 「这里通常指的是演化意义上的选择，但**进入临床试验的选择同样重要**。」

然后他给了一个漂亮的例子：假如基因型能预示疾病的有无，且等位基因 $a$ 对疾病为显性，那么我们便预计试验中**不会有 $AA$ 患者**。入组比例是 $2p(1-p)+(1-p)^2$，于是（式 25.4）：

$$P(Aa)=\frac{2p(1-p)}{2p(1-p)+(1-p)^2}=\frac{2p}{1+p},\qquad P(aa)=1-\frac{2p}{1+p}=\frac{1-p}{1+p} \tag{25.4}$$

**这个偏差有多大？** 本讲复算：

| $p(a)$ | 入组比例 | $P(Aa)$ | $P(aa)$ | $P(Aa)$ 比 H–W 高 |
|---|---|---|---|---|
| 0.1 | 0.9900 | 0.1818 | 0.8182 | 0.0018 |
| 0.3 | 0.9100 | 0.4615 | 0.5385 | 0.0415 |
| 0.5 | 0.7500 | 0.6667 | 0.3333 | 0.1667 |
| 0.7 | 0.5100 | 0.8235 | 0.1765 | 0.4035 |
| 0.9 | 0.1900 | 0.9474 | 0.0526 | 0.7674 |

$p=0.5$ 时杂合子从 0.50 抬到 0.67，$p=0.9$ 时从 0.18 抬到 0.95。**这不是小修正。**

Senn 的处理方式是绕开它：「我们会假定情形并非如此，而是三种基因型以 H–W 频率存在。倘若基因-治疗交互作用关乎**药物代谢**而非疾病过程本身，这一假定或许便是合理的。」

> **教学补充**：这个让步的条件值得记住。**只有当代谢型交互作用与疾病易感性无关时，H–W 才在试验样本里成立。** 如果某个等位基因既影响代谢又影响疾病风险（多效性），那么试验样本的基因型频率会同时被两个机制扭曲，而 25.5 节的所有权重都会失准。Senn 没有展开这一点。

### 25.6.2　显性与隐性的估计很简单

Senn 说：「显性与隐性两种情形下的最小二乘估计都极为简单。我们只需把患者恰当地合并，由此造出两个组，然后计算该组的平均处理效应。」

- 显性：$AA+Aa$ 的均值 vs $aa$ 的均值；
- 隐性：$AA$ 的均值 vs $Aa+aa$ 的均值。

方差就是两组均值之差的方差。用 H–W 频率，$N$ 为总数：

$$\text{显性乘子}=\frac{1}{(1-p)^2}+\frac{1}{1-(1-p)^2}$$

$$\text{隐性乘子}=\frac{1}{p^2}+\frac{1}{1-p^2}$$

（因为两组人数分别是 $N(1-p)^2$ 与 $N[1-(1-p)^2]$，等等。）

**最优值**：

- 隐性：$p=1/\sqrt2$，此时 $p(aa)=1/2$，两组**同样常见**，乘子 $=4$。
- 显性：$p=1-1/\sqrt2$，同理，乘子 $=4$。

Senn 的解释：「之所以这是最优值，道理不难解释：它正是使 $p(aa)=p^2=(1/\sqrt2)^2=1/2$ 的那个取值。因此，这个取值使得要加比较的两个表型同样常见。」

### 25.6.3　线性情形复杂得多

「只有在两种纯合子基因型出现频率相等时」，25.5 节的权重 $(-1,0,1)$ 才适用。否则要用 (25.A.4) 的权重，即图 25.7 的三条线。

**结论**：对比的方差「很可能很高」，最低值是 $4/N$（只在显性/隐性的最优点取到）。线性和通用最低只能到 $8/N$。

**而且你还不知道该用哪个。** Senn 的原话（印刷页 559）：「我们不但大概率用上低效的对比，还多半无法确知该用哪一个。」

> **作者观点**：这是本章最实用的一句。它把 25.5 节的技术分析转成了一个设计原则：**药物遗传学试验的方差问题，不是「算得不够精」，而是「模型不确定」**。这与第 9 讲亚组分析的问题是同一个：你不知道哪个亚组该看，于是你要么全看（多重性），要么猜（选错就损失效能）。

---

## 25.7　富集研究

### 25.7.1　策略与它的两个麻烦

25.6 节的问题提示一个策略：**对特定基因型过度取样**。若怀疑某个格外罕见的等位基因确有关系，这看上去颇有吸引力。

Senn 列了两个麻烦：

1. **招募时间**（第 9 讲已讨论）：对临床试验中前来就诊的患者不等地取样，会把达到某个目标总数所需的时间拖长。
2. **必须先基因分型**：「在作出招募决定之前，潜在患者必须先完成基因分型。依我看来，实际操作的困难相当大。」

### 25.7.2　算一笔账：富集到底省不省人

Senn 只给了定性判断。本讲把它算成数字。

**设定**：检验基因-治疗交互作用，效应量 $\delta$，组内标准差 $\sigma$，双侧 $\alpha=0.05$，效能 80%。

- **全人群 2×2 设计**：四个基因型×治疗格，每格 $n$ 人。交互作用对比的方差约为 $4\sigma^2/n$。要 $4\sigma^2/n=(\sigma/\delta)^2(z_{0.975}+z_{0.80})^2$，得每格

$$n=\frac{4(z_{0.975}+z_{0.80})^2\sigma^2}{\delta^2}=4\times2.8016^2\approx31.40\ \frac{\sigma^2}{\delta^2}$$

四格共 **125.58** 个 $\sigma^2/\delta^2$ 单位。

- **富集设计**：只招携带者，两组比较，每组 $m=2(z_{0.975}+z_{0.80})^2\approx15.70$，共 **31.40** 名携带者。

若携带率是 $q$，要筛查 $2m/q=31.40/q$ 人才能凑够。

**盈亏平衡**：$31.40/q=125.58\implies q=0.25$。

| $q$ | 富集需筛查 | 全人群需入组 | 谁更省 |
|---|---|---|---|
| 0.02 | 1569.78 | 125.58 | 全人群 |
| 0.05 | 627.91 | 125.58 | 全人群 |
| 0.10 | 313.96 | 125.58 | 全人群 |
| 0.25 | 125.58 | 125.58 | 持平 |
| 0.50 | 62.79 | 125.58 | 富集 |
| 0.80 | 39.24 | 125.58 | 富集 |

**结论**：$q>1/4$ 时富集筛查的人更少；$q<1/4$ 时富集反而更费人。

> **教学补充**：这个结论对 Senn 的论证是一个补充，也是一个反讽。他设想富集的动机是「格外罕见的等位基因」——而那正是 $q$ 很小的情形，恰恰是富集**最不划算**的地方。富集真正划算的场合是 $q$ 中等偏大，但那时你也不需要富集（全人群设计已经够用）。
>
> 而且这还没算：基因分型的钱、筛查失败者的时间、富集后**外推性的损失**（你只证明了携带者中的效应，非携带者怎么办？）。Senn 说「依我看来，实际操作的困难相当大」，算术支持他。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.7　富集设计的盈亏平衡</p>
    <p class="viz-sub">拖动滑块改携带率 $q$。柱高是「要筛查/入组多少人」（以 $\sigma^2/\delta^2$ 为单位）。全人群设计恒为 125.6；富集设计随 $1/q$ 上升。交点 $q=0.25$。公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-q">携带率 q <output id="ch25-q-out">0.05</output></label>
        <input type="range" id="ch25-q" min="0.02" max="0.90" step="0.01" value="0.05">
      </div>
    </div>
    <div id="fig-ch25-enrich"></div>
    <div class="viz-readout prose" id="read-ch25-enrich"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>富集（需筛查）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>全人群（需入组）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-enrich");
    var read = document.getElementById("read-ch25-enrich");
    var qEl = document.getElementById("ch25-q");
    var qOut = document.getElementById("ch25-q-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    var Z = 2.8016;           // z(0.975) + z(0.80)
    var M_ARM = 2 * Z * Z;    // 每组携带者
    var ALL = 4 * 4 * Z * Z;  // 四格 × 每格

    function draw() {
      var q = +qEl.value;
      qOut.textContent = q.toFixed(2);
      var screen = 2 * M_ARM / q;

      var ch = new S.Chart(host, {
        height: 300,
        xLabel: "携带率 q",
        yLabel: "人数（σ²/δ² 单位，对数）",
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return Math.pow(10, v * 4).toFixed(0); }
      });
      ch.setScales([0, 1], [0, 1]).axes();

      function mapY(v) {
        return Math.min(Math.log10(Math.max(v, 1)) / 4, 1);  // 1 -> 10000
      }

      var pts = [];
      for (var i = 2; i <= 100; i++) {
        var qq = i / 100;
        pts.push({ x: qq, y: mapY(2 * M_ARM / qq) });
      }
      ch.line(pts, { color: "var(--series-2)", width: 2.4 });
      ch.hline(mapY(ALL), { color: "var(--series-4)", dash: "5 4", label: "全人群 " + ALL.toFixed(1) });
      ch.vline(0.25, { color: "var(--ink-3)", dash: "3 3" });
      ch.dots([{ x: q, y: mapY(screen) }], { color: "var(--series-2)", r: 4.5, ring: true });

      var msg = "$q$ = <b>" + q.toFixed(2) + "</b>：富集需筛查 <b>" + screen.toFixed(1) +
        "</b>，全人群需入组 <b>" + ALL.toFixed(1) + "</b>。";
      msg += "<br>";
      if (q > 0.25) {
        msg += "富集更省 —— 但 $q$ 这么大时，全人群设计本来就不缺携带者。";
      } else if (Math.abs(q - 0.25) < 1e-9) {
        msg += "恰好持平。";
      } else {
        msg += "<b>富集更费人</b>：要多筛查 " + ((screen / ALL - 1) * 100).toFixed(0) + "%。";
        msg += "<br>而「格外罕见的等位基因」正是 $q$ 小的情形 —— 富集在最想用它的时候最不划算。";
      }
      read.innerHTML = msg;
    }

    qEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 25.7.3　与导入期筛选的类比

Senn 指出这与「随机化之前用导入期筛选患者依从性」的文献有关。想法相同：**提高试验中将会获益的患者比例**——前者因为确实在服药，后者因为遗传上合适。

但「关于筛选依从性的文献远未一致认为这是个好主意」。怀疑性的观点见 Brittain & Wittes (1990)、Schechtman & Gordon (1993)；较肯定的见 Lang et al. (1991)；设计讨论见 Gewandter et al. (2014)。

> **教学补充**：这个类比的价值在于它揭示了一个共同结构。**筛选总是提高「试验内的效应」，同时降低「试验外的可推广性」**——因为你把不适合的人排除了，而真实世界里有这些人。药物遗传学的富集与依从性导入期的差别，只在于筛选依据不同（基因型 vs 依从性），代价的结构完全一样。

---

## 25.8　「基于基因的治疗，其经济学理由显而易见」

### 25.8.1　其实并不显而易见

Senn 的标题是一句反话（印刷页 559）。他先承认诊疗一体化（theranostics）的存在——尽管它「完全同样可以叫作诊治一体化（diapeutics）」。这类组合不限于遗传学：乳腺癌的受体状态就是治疗方案的重要决定因素。

然后他给了本章最好的一个论证（印刷页 560）：

> 「设想我们能把患者分成两组，两组大致同样常见，两组之间的遗传差异极大——其中一组患有一种巨大的染色体缺陷，并表现为远为糟糕的预后——而且，用以把患者辨认为这一组或那一组的诊断程序**既不花钱又易于施行**。这差不多就是为研究基因-治疗交互作用与诊疗一体化策略留出用武之地所能有的最佳条件了。嘿，这种情形确实存在。这两个组就是**男性与女性**；而在美国和英国，男性出生时的期望寿命比女性要少上四到五年。然而，男女用法用量有别的药物少得令人吃惊。」

**这个论证的结构**：找一个满足全部理想条件的现成例子（大效应、低成本、易识别、常见），看它产生了多少个体化用药。答案：几乎为零。**如果连这个都不行，那么基因分型凭什么行？**

> **作者观点**：这是全章最有说服力的一段，也是最容易被误读的一段。它不是「性别不重要」，而是「**可识别性不等于有用性**」。知道患者是男是女很容易，但知道之后没有多少可做的事——因为治疗选择的差异并不存在。

### 25.8.2　真正的条件

Senn 把条件说得很清楚（印刷页 560）：

> 「至少原则上确实存在一些情形，其中诊疗一体化策略会对患者有益。但条件不只是策略中诊断那一部分有可能带来好消息或坏消息，它还必须**有可能改变治疗的选择**。如果发生的只是预后判断变了，却并没有提示出另一种策略，那么对患者作基因分型便带来不了任何好处。」

**两个条件**：

1. 检测必须能分类（好消息/坏消息）；
2. 分类必须**改变行动**。

第 2 条是关键。很多生物标志物满足第 1 条而不满足第 2 条——它们提供预后信息，但不提供治疗选择。

### 25.8.3　式 (25.5)–(25.9)：把账算出来

Senn 用一个「简单虽不现实」的例子（印刷页 561）。

**设定**：

- 药物 $D_1$，疗效受单基因座修饰，一个等位基因完全显性。表型 $Pt_1$ 以概率 $\theta$ 出现，且从 $D_1$ 获得更大获益。
- 变换获益尺度，使 $Pt_1$ 的获益为 1，$Pt_0$ 的获益为 0。
- 未基因分型的患者服 $D_1$ 的期望获益：

$$B_n=(1-\theta)\times0+\theta\times1=\theta \tag{25.5}$$

- 另有药物 $D_2$，获益不受表型修饰，记为 $\phi$。要让检测有意义，必须

$$0<\phi<1 \tag{25.6}$$

因为若 $\phi>1$，不论表型如何都会选 $D_2$；若 $\phi<0$，一律选 $D_1$。

- 完美区分表型时：以概率 $1-\theta$ 诊断为 $Pt_0$，选 $D_2$，获益 $\phi$；以概率 $\theta$ 诊断为 $Pt_1$，选 $D_1$，获益 1。于是

$$B_t=(1-\theta)\phi+\theta \tag{25.7}$$

- 两者之差：

$$B_t-B_n=(1-\theta)\phi \tag{25.8}$$

**「它恒为正数，所以开展这项检测是有价值的。」**

### 25.8.4　但 Senn 立刻说这「把道理说过头了」

（印刷页 561）理由是一个**开发现实**：

> 「任何在平均意义上显示不出充分疗效的治疗，其开发都有极大的困难。若平均疗效不尽如人意，我们恐怕很难沿着药物探索之路走得足够远，去研究基因-治疗交互作用——何况要搜寻的基因有那么多。这意味着，若 $\phi$ 是 $D_2$ 所设定的标准，那么除非 $\phi\le\theta$，$D_1$ 在平均意义上便达不到它。」

于是实践中：

$$B_t-B_n\le(1-\theta)\theta \tag{25.9}$$

**这个上限有多小？** $(1-\theta)\theta$ 在 $\theta=0.5$ 处取最大值 $0.25$。

**即便检测完美、免费、零延迟，也只能买到 1/4 个单位的获益。**

### 25.8.5　而成本一侧要乘 $1/\theta$

Senn 的最后一段（印刷页 561）：

> 「申办方若采用诊疗一体化策略而非『一刀切』的做法，为了带来同样的收入（已扣除除诊断成本之外的全部成本），不得不谋求怎样的回报。若原先每位患者的净收入是 $R$，那它现在就得变成 $R/\theta$。」

**为什么是 $R/\theta$？** 因为只有 $\theta$ 比例的患者会用 $D_1$。要维持同样的总收入，每位用药患者的净收入必须放大 $1/\theta$ 倍。

| $\theta$ | 需要的价格（原 $R=1000$） | 涨价幅度 |
|---|---|---|
| 0.1 | 10 000 | +9 000 |
| 0.2 | 5 000 | +4 000 |
| 0.5 | 2 000 | +1 000 |

**再加上**：「价格上还须加上一笔颇为可观的数目，用来支付额外的开发费用，而诊断程序总得有人付账。」

**Senn 的结论**（印刷页 562）：

> 「制药业的市场部门对动用浴室体重秤来做诊断表现出普遍的嫌恶，这与他们对药物遗传学的钟爱对照得颇为古怪。然而也许，药物遗传学非但不是开发成本不断攀升这一顽疾的一剂解药，**反倒是问题的一部分**。」

> **作者观点**：这是全章最尖刻的一句，也是最少被引用的一句。它的逻辑是：**诊疗一体化把「一个药卖给所有人」变成「一个药卖给 $\theta$ 比例的人」**，而开发成本没有相应减少。所以它在商业上是一个**缩小市场**的策略，除非能大幅提价。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.8　式 (25.5)–(25.9)：检测的收益上限与价格倍数</p>
    <p class="viz-sub">拖动滑块改表型概率 $\theta$ 与替代药获益 $\phi$。上图是收益差 $B_t-B_n=(1-\theta)\phi$ 与上限 $(1-\theta)\theta$；下图是维持收入所需的价格倍数 $1/\theta$。公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-theta">表型概率 θ <output id="ch25-theta-out">0.30</output></label>
        <input type="range" id="ch25-theta" min="0.05" max="0.95" step="0.01" value="0.30">
      </div>
      <div class="ctl">
        <label for="ch25-phi">替代药获益 φ <output id="ch25-phi-out">0.30</output></label>
        <input type="range" id="ch25-phi" min="0.00" max="1.00" step="0.01" value="0.30">
      </div>
    </div>
    <div id="fig-ch25-ther"></div>
    <div class="viz-readout prose" id="read-ch25-ther"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>收益差 $B_t-B_n$</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>上限 $(1-\theta)\theta$</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>价格倍数 $1/\theta$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-ther");
    var read = document.getElementById("read-ch25-ther");
    var thEl = document.getElementById("ch25-theta");
    var thOut = document.getElementById("ch25-theta-out");
    var phEl = document.getElementById("ch25-phi");
    var phOut = document.getElementById("ch25-phi-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var th = +thEl.value, ph = +phEl.value;
      thOut.textContent = th.toFixed(2);
      phOut.textContent = ph.toFixed(2);

      var ch = new S.Chart(host, {
        height: 340,
        xLabel: "表型概率 θ",
        yLabel: "获益 / 价格倍数",
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return (v * 6).toFixed(1); }
      });
      ch.setScales([0, 1], [0, 1]).axes();

      // 上限曲线 (1-θ)θ，缩放到 [0,1]
      var cap = [];
      for (var i = 0; i <= 100; i++) {
        var q = i / 100;
        cap.push({ x: q, y: q * (1 - q) / 0.25 * 0.5 });
      }
      ch.line(cap, { color: "var(--series-4)", width: 2, dash: "5 3" });

      // 价格倍数 1/θ，截断到 6
      var price = [];
      for (var j = 5; j <= 100; j++) {
        var q2 = j / 100;
        price.push({ x: q2, y: Math.min(1 / q2, 6) / 6 });
      }
      ch.line(price, { color: "var(--series-5)", width: 1.8, dash: "2 4" });

      var gain = S.benefitGain(th, ph);
      var capv = th * (1 - th);
      ch.dots([{ x: th, y: gain / 0.25 * 0.5 }], { color: "var(--series-2)", r: 5, ring: true });
      ch.vline(th, { color: "var(--ink-3)", dash: "3 3" });

      var msg = "$\\theta$ = <b>" + th.toFixed(2) + "</b>，$\\phi$ = <b>" + ph.toFixed(2) + "</b>：";
      msg += "$B_n$ = <b>" + S.benefitNoTest(th).toFixed(3) + "</b>，$B_t$ = <b>" +
        S.benefitTest(th, ph).toFixed(3) + "</b>，收益差 = <b>" + gain.toFixed(3) + "</b>。";
      msg += "<br>上限 $(1-\\theta)\\theta$ = <b>" + capv.toFixed(3) + "</b>";
      if (ph <= th) {
        msg += "（$\\phi\\le\\theta$，符合开发现实）。";
      } else {
        msg += "。<b>但此时 $\\phi>\\theta$，$D_1$ 在平均意义上达不到 $D_2$ 的标准 —— 这个方案走不到三期。</b>";
      }
      msg += "<br>维持收入所需价格倍数 $1/\\theta$ = <b>" + (1 / th).toFixed(2) + "</b>。";
      read.innerHTML = msg;
    }

    thEl.addEventListener("input", draw);
    phEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 25.9　二分狂热与应答

### 25.9.1　先承认正面例子

Senn 在这一节开头明确说（印刷页 562）：「上述说法也许显得颇为消极。然而，我的立场并不是认为个体化医学全无用武之地，而是认为**朴素的分析夸大了它的用武之地**。」

两个正面例子：

- **糖尿病分型**：疾病三千多年前已被识别，但要到 1930 年代 Falta 与 Himsworth 各自独立的工作，才形成两种类型的恰当理解。本世纪头十年 Pearson、Hattersley 等人的工作确认：带某种单基因变异的患者可以用**磺脲类**（通常治 2 型）而不是**胰岛素**（通常治 1 型）。
- **溃疡**：过去治疗极为碰运气，常以转诊外科收场。后来 H₂ 拮抗剂（Black 等 1972）→ 质子泵抑制剂（Sachs 等 1976）→ 确认幽门螺杆菌是常见致病因子（Marshall & Warren 1984，诺贝尔奖）→ 简易检测（Graham 等 1987）→ 克拉霉素（Logan 等 1992）。

**但 Senn 在溃疡这个例子上加了一个关键的转折**（印刷页 562）：

> 「当然，其中确有诊断的成分（检出幽门螺杆菌感染）；但**即便在其致病作用被识别之前，甚至在它并非病因的场合，十分有效的溃疡治疗手段也已经开发出来了**（Gustafson & Welling 2010）。」

> **教学补充**：这句话的分量比它看起来重。它说的不是「诊断没用」，而是「**疗效可以先于机制理解而存在**」。质子泵抑制剂在幽门螺杆菌被确认为病因之前就已经有效了。所以「先搞清机制再治」不是唯一的路，甚至不是历史上最常走的路。

### 25.9.2　二分法的五条问题

Senn 说：「仅凭对基线差值的二分化就把患者标为应答者或非应答者，**既不合逻辑也没有效果**。」（印刷页 562）

五条问题，逐条独立：

**第一，与基线比较不足以判断因果。**（第 3、7 讲）这类差值除了反映治疗效应，还反映**长期趋势、均值回归、受试者内的随机变异**。

**第二，二分要用任意阈值。**「阈值不同，答案便不同。」

**第三，同一个人会在不同场合被标成不同类别。**（Senn 2003a）这是前两条的**后果**，但它本身值得单列——因为它意味着「应答者」这个标签**不稳定**。

**第四，二分化造成相当大的信息损失。**（8.2.4 节；Fedorov et al. 2009；Senn & Julious 2009）

**第五，两个标签助长了没有根据的因果解释。**「从而使研究者在个体化医学有多大的用武之地这一问题上受到误导。」

> **作者观点**：第五条是 Senn 真正在意的。前四条是技术性的（可以修正），第五条是**概念性的**：一旦你把「应答者」当成一个自然类别，你就会开始问「占多少比例」，而这个问题本身预设了那个类别存在。Senn 说这种做法「替代不了真正必需的东西，也就是细心辨认变异的来源」。

### 25.9.3　表 25.7：FDA 的数字

Senn 拿 FDA 2013 年的《为个体化医学铺路》当反面教材。该文件的图 25.2（本书表 25.7）给出各适应证「治疗无效」的患者百分比：

| 适应证 | 无效百分比 |
|---|---|
| 抑郁 | 38% |
| 哮喘 | 40% |
| 心律失常 | 40% |
| 糖尿病 | 43% |
| 偏头痛 | 48% |
| 关节炎 | 50% |
| 骨质疏松 | 52% |
| 阿尔茨海默病 | 70% |
| 癌症 | 75% |

中位数 48%，均值 50.67%，极差 38–75 个百分点。

**Senn 的四条批评**（印刷页 563）：

1. **「癌症 75% 无效」是什么意思？** 癌症是好几种病，睾丸癌疗效接近 100%，胶质母细胞瘤与肺癌（五年生存）非常低。
2. **数据引自 2001 年的论文**（Spear et al. 2001）。「该机构为何要引用（至少）已过时 12 年的数据？」考虑到 Collins 1999 年承诺 2010 年会有治疗革命，「这中间的落差可谓巨大」。
3. **源头不可重复**。查那篇论文，它说「我们基于已发表的数据，分析了几种重要疾病中若干主要药物的疗效」（第 201 页），来源是 **2000 年版《医师案头参考》**。「即便这部著作真能给出避开我们已讨论过的诸多陷阱的数字（我确信它做不到），其方法也是不可重复的。」
4. **「该机构向来以对证据持怀疑、保守的态度著称，可在这里，它的批判能力却不知所踪。」**

> **作者观点**：第 4 条是全书对监管机构最直接的批评之一。值得注意的是 Senn 的措辞——他不是说 FDA 错了，而是说 FDA **在这一处放弃了自己一贯的标准**。这是「以子之矛」的论证。

### 25.9.4　Nexium：NNT 的三种读法

Senn 的第二个例子来自 Schork (2015) 在 *Nature* 上的论文。该文「提出许多有趣的观点，却落入了这样一个陷阱：以为需治数（NNT）提供了判定应答者比例的手段」。

Schork 的图 1（本书图 25.9）给出当时美国最畅销 10 种药的 NNT。以 Nexium 为例：图上 1 个实心圆代表「应答者」，24 个空心圆代表非应答者，**NNT = 25**。

**Senn 的第一步：查出处。** Nexium 的通用名是艾司奥美拉唑，质子泵抑制剂——正是 25.9.1 节说的那类「疗效极高」的抗酸药。NNT = 25 高得意外。出处是 Gralnek et al. (2006) 的荟萃分析。

**第二步：看对照是什么。** 「其中的对照**并非安慰剂**，而是其他质子泵抑制剂。」原文：

> 「对 10 项研究（n = 15,316）进行了荟萃分析。第 8 周时，艾司奥美拉唑使 EE 愈合概率相对提高 5%（RR，1.05；95% CI 1.02–1.08），由此得到 4% 的绝对风险降低，需治数为 25。」

**第三步：拆一个具体试验。** Labenz et al. (2005)，3000 多例，艾司奥美拉唑 vs 泮托拉唑：

| 时点 | 艾司奥美拉唑 | 泮托拉唑 | 差 | NNT |
|---|---|---|---|---|
| 8 周 | 92.1% | 87.3% | 4.8% | 20.83 |
| 4 周 | 79.0% | 71.3% | 7.7% | 12.99 |

**同一个试验，换个时点，NNT 从 21 变成 13。**

**第四步：Senn 的关键论证**（印刷页 565）：

> 「可是，这两个需治数都不能告诉我们：与泮托拉唑相比，服用艾司奥美拉唑使多少患者得到了好处。两个数字都与下面这种情形完全相容：
>
> (1) 无论服用两种治疗中的哪一种，最终所有患者都会愈合。
> (2) 每一位患者服用艾司奥美拉唑都会比服用泮托拉唑愈合得更快。
>
> 若我们所关心的只是最终能否愈合，那么两种治疗之间便无可取舍；**就决策而言，真正的需治数是无穷大**。然而，若我们关心的是愈合所需的时间（依我看来这是更合理的立场），那么就决策而言**真正的需治数是 1**：每一位患者都应当给予艾司奥美拉唑。」

> **教学补充**：这段论证的力量在于它给出**两个相反的答案**，而两者都与数据完全相容。所以「NNT = 25」这个数字**不携带决策信息**——它只是「某个时点上两个累积概率之差」的倒数。Senn 的结论：「简言之，需治数对于个体化医学有多大施展空间，什么也没有告诉我们。」

**本讲把这条曲线画出来。** 用 8 周的两个率拟合指数愈合模型（$\lambda_E=-\ln(1-0.921)/8=0.3173$/周，$\lambda_P=0.2579$/周）：

| $t$（周） | 艾司奥美拉唑愈合率 | 泮托拉唑愈合率 | NNT |
|---|---|---|---|
| 1 | 0.2719 | 0.2274 | 22.46 |
| 2 | 0.4698 | 0.4030 | 14.97 |
| 3 | 0.6140 | 0.5388 | 13.29 |
| 3.5 | 0.6706 | 0.5946 | **13.15** |
| 4 | 0.7189 | 0.6436 | 13.28 |
| 6 | 0.8510 | 0.7873 | 15.69 |
| 8 | 0.9210 | 0.8730 | 20.83 |
| 12 | 0.9778 | 0.9547 | 43.38 |
| 26 | 0.9997 | 0.9988 | 1040.12 |
| 52 | 1.0000 | 1.0000 | 700789.86 |

**NNT 的最小值**在 $t^*=\ln(\lambda_E/\lambda_P)/(\lambda_E-\lambda_P)=3.4893$ 周，此时 NNT = **13.15**——正是书上 4 周那个 13。

**$t$ 再大**，两者都接近 100%，NNT 趋于无穷；**$t$ 再小**，两者都接近 0%，NNT 也趋于无穷。

所以「NNT = 13」不是药物的属性，是「**在 NNT 最小的那个时刻量的**」的结果。

顺带核对：这个模型在 4 周预测 71.9% vs 64.4%，观察值是 79.0% vs 71.3%——差 1 个百分点左右。所以模型基本说对了，上面的分析不是凭空外推。

若关心的是「愈合要多久」：期望愈合时间 3.152 周 vs 3.877 周，每位患者平均快 **0.725 周（5.1 天）**。按这个口径，**每一位患者都获益**，真正的 NNT = 1。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.9　NNT 随「何时量」而变：同一个试验的三个答案</p>
    <p class="viz-sub">用 8 周两个愈合率拟合指数模型，画出 NNT 随时间的变化。滑块移动测量时点 $t$。曲线在 $t^*\approx3.49$ 周处取最小值 13.15，向两侧都趋于无穷。原书 25.2.9 节数据的教学拟合。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-tn">测量时点 t（周） <output id="ch25-tn-out">8.0</output></label>
        <input type="range" id="ch25-tn" min="0.5" max="52" step="0.5" value="8">
      </div>
    </div>
    <div id="fig-ch25-nnt"></div>
    <div class="viz-readout prose" id="read-ch25-nnt"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>NNT</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>最小值 13.15</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-nnt");
    var read = document.getElementById("read-ch25-nnt");
    var tEl = document.getElementById("ch25-tn");
    var tOut = document.getElementById("ch25-tn-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    var LAM_E = -Math.log(1 - 0.921) / 8;
    var LAM_P = -Math.log(1 - 0.873) / 8;
    var T_STAR = S.nntMinTime(LAM_E, LAM_P);
    var NNT_MIN = S.nntAtTime(T_STAR, LAM_E, LAM_P);

    function draw() {
      var t = +tEl.value;
      tOut.textContent = t.toFixed(1);

      var ch = new S.Chart(host, {
        height: 340,
        xLabel: "测量时点 t（周）",
        yLabel: "NNT（对数）",
        xDomain: [0, 52], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return Math.pow(10, v * 4).toFixed(0); }
      });
      ch.setScales([0, 52], [0, 1]).axes();

      function mapY(v) {
        return Math.min(Math.log10(Math.max(v, 1)) / 4, 1);  // 1 -> 10000
      }

      var pts = [];
      for (var i = 1; i <= 400; i++) {
        var tt = 52 * i / 400;
        pts.push({ x: tt, y: mapY(S.nntAtTime(tt, LAM_E, LAM_P)) });
      }
      ch.line(pts, { color: "var(--series-2)", width: 2.4 });

      ch.hline(mapY(NNT_MIN), { color: "var(--series-4)", dash: "5 4",
                                label: "最小值 " + NNT_MIN.toFixed(2) });
      ch.vline(T_STAR, { color: "var(--ink-3)", dash: "3 3" });
      ch.vline(4, { color: "var(--series-5)", dash: "2 4" });
      ch.vline(8, { color: "var(--series-5)", dash: "2 4" });
      ch.dots([{ x: t, y: mapY(S.nntAtTime(t, LAM_E, LAM_P)) }],
              { color: "var(--series-2)", r: 5, ring: true });

      var nnt = S.nntAtTime(t, LAM_E, LAM_P);
      var pE = 1 - Math.exp(-LAM_E * t);
      var pP = 1 - Math.exp(-LAM_P * t);

      var msg = "$t$ = <b>" + t.toFixed(1) + "</b> 周：愈合率 <b>" + pE.toFixed(4) +
        "</b> vs <b>" + pP.toFixed(4) + "</b>，差 <b>" + (pE - pP).toFixed(4) +
        "</b>，NNT = <b>" + (nnt > 1e5 ? nnt.toExponential(2) : nnt.toFixed(2)) + "</b>。";
      msg += "<br>$t^*$ = <b>" + T_STAR.toFixed(3) + "</b> 周时 NNT 最小，为 <b>" +
        NNT_MIN.toFixed(2) + "</b>。";
      if (t < T_STAR - 0.3) {
        msg += "<br>现在在最小值的<b>左侧</b>：两种药都还没起效，差被压缩。";
      } else if (t > T_STAR + 0.3) {
        msg += "<br>现在在最小值的<b>右侧</b>：两者都接近 100%，天花板把差压扁。";
      } else {
        msg += "<br>现在接近最小值 —— 这是「NNT 最漂亮」的时点。";
      }
      msg += "<br>换个问题（愈合要多久）：每位患者平均快 5.1 天，NNT = 1。";
      read.innerHTML = msg;
    }

    tEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 25.10　用方差之差识别应答变异

### 25.10.1　Fisher 的一封信

Senn 引了 1938 年 2 月 18 日 Fisher 致 Henry Daniels 的信（Bennett 1990，第 64 页）：

> 「……假如这一检验是在某种植物的两个品种之间进行的，那么方差确实存在差异这一事实就表明：在某些条件下一个品种更好，而在另一些条件下它却更差。」

**Senn 加了一个必要的澄清**（印刷页 565）：Fisher 考虑的是**均值没有重要差异**的情形。此时方差之差指示的是所谓的**定性交互作用**（qualitative interaction，Gail & Simon 1985）。

「更一般地说，倘若观测到均值存在差异，那么方差之差也可能与**所有患者都获益、只是程度不同**这一情形完全相容。」

> **教学补充**：这个澄清是本节的全部要害。方差差异**只能**在均值为零时被解释为「有人受害」；一旦均值不为零，它就可能只是「获益程度不同」。这是逻辑上的单向蕴含：
>
> - 恒定效应 $\implies$ 方差齐性（在所有尺度上）；
> - 方差齐性 $\not\implies$ 恒定效应。

### 25.10.2　文献的结论与它的局限

Senn 列了几篇用这个思路研究成组试验的综述：Cortes et al. (2018)、Mills et al. (2020)、Plöderl & Hengartner (2019)。「这些综述所发现的方差差异至多不过是些许差异。」

然后他引 Cortes et al. 自己的话（印刷页 565）：

> 「我们研究的主要局限来自这样一个事实：虽然在所选尺度上恒定的效应总是蕴含方差齐性，反过来却不然；也就是说，方差齐性并不必然蕴含恒定的效应。」

Senn 的建议：「在可行的地方，采用 n-of-1 试验是一种更优的方法。然而有许多适应证做不到这一点，于是这也许是一种可以接受的次优选择。当然，拟合与基线因素的交互作用，也是一种可以广泛使用的技术。」

> **作者观点**：注意 Senn 在这里的态度比 25.9 节温和得多。方差差异法虽然弱，但它是**基于一个正确的逻辑蕴含**（恒定效应 → 方差齐），而不像「应答者比例」那样基于一个错误的概念。所以他称之为「可以接受的次优选择」。

### 25.10.3　算一算这个方法有多弱

**设定**：患者效应 $e\sim N(\mu,\tau^2)$，与基线独立；基线 sd 为 $\sigma$。

- 治疗组方差：$\sigma^2+\tau^2$
- 对照组方差：$\sigma^2$
- 方差比：$R=1+\tau^2/\sigma^2$

**关键问题**：给定 $R$，能推出多少「获益者比例」？

| $\mu/\sigma$ | $\tau/\sigma$ | 方差比 $R$ | 获益者比例 $\Phi(\mu/\tau)$ |
|---|---|---|---|
| 0.00 | 0.45 | 1.200 | **0.5000** |
| 0.30 | 0.45 | 1.200 | 0.7489 |
| 0.50 | 0.45 | 1.200 | 0.8683 |
| 1.00 | 0.45 | 1.200 | **0.9874** |

**同一个方差比 1.20，对应的获益者比例从 50% 到 98.7%。** 方差比本身分不开这些情形。

**能推的只有一个方向**：恒定效应（$\tau=0$）必然方差齐（$R=1$）。所以 $R\ne1$ **排除**了「人人同样获益」，但没告诉我们获益者占多少。

**检测方差比要多少人？** 对数尺度近似，$\mathrm{SE}(\ln R)\approx\sqrt{4/(n-1)}$：

| 方差比 | $n=100$ | $n=200$ | $n=500$ |
|---|---|---|---|
| 1.10 | 0.069 | 0.099 | 0.185 |
| 1.20 | 0.146 | 0.250 | 0.530 |
| 1.50 | 0.523 | 0.816 | 0.995 |
| 2.00 | 0.932 | 0.998 | 1.000 |

**对照**：检测 0.5$\sigma$ 的均值差，每组只需约 63 人就有 80% 效能。

**检测 20% 的方差比，每组 200 人只有约 25% 效能。**

> **教学补充**：这就是为什么那些综述「至多只找到些许方差差异」——**不是没有，是看不见**。方差是一个二阶矩，估计它的精度远低于均值。要检测一个对决策有意义的方差差异，样本量通常要比检测均值差大一个数量级。
>
> 这个观察反过来支持 Senn 的判断：方差差异法的「些许差异」**不能**被解释为「应答变异很小」，它只能被解释为「这项研究没有足够的效能」。**阴性结果不等于零。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 25.10　方差比能推出什么：同一 $R$，不同的获益者比例</p>
    <p class="viz-sub">患者效应 $e\sim N(\mu,\tau^2)$。滑块改 $\mu/\sigma$ 与 $\tau/\sigma$。左图是两组的效应分布，右图给出方差比与获益者比例 $\Phi(\mu/\tau)$。注意：同一方差比对应一整条获益者比例的取值。教学构造，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch25-mu">均值 μ/σ <output id="ch25-mu-out">0.00</output></label>
        <input type="range" id="ch25-mu" min="-1.5" max="2.0" step="0.05" value="0">
      </div>
      <div class="ctl">
        <label for="ch25-tau">异质性 τ/σ <output id="ch25-tau-out">0.45</output></label>
        <input type="range" id="ch25-tau" min="0.00" max="1.50" step="0.01" value="0.45">
      </div>
    </div>
    <div id="fig-ch25-var"></div>
    <div class="viz-readout prose" id="read-ch25-var"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>治疗组（sd = √(1+τ²)）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>对照组（sd = 1）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-ch25-var");
    var read = document.getElementById("read-ch25-var");
    var muEl = document.getElementById("ch25-mu");
    var muOut = document.getElementById("ch25-mu-out");
    var tauEl = document.getElementById("ch25-tau");
    var tauOut = document.getElementById("ch25-tau-out");
    if (!host || !window.Senn) return;
    var S = window.Senn;

    function draw() {
      var mu = +muEl.value, tau = +tauEl.value;
      muOut.textContent = mu.toFixed(2);
      tauOut.textContent = tau.toFixed(2);
      var sdT = Math.sqrt(1 + tau * tau);
      var R = 1 + tau * tau;

      var ch = new S.Chart(host, {
        height: 320,
        xLabel: "效应（以对照组的 σ 为单位）",
        yLabel: "密度",
        xDomain: [-4, 6], yDomain: [0, 1],
        xTicks: 5, yTicks: 4,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return (v * 1.1).toFixed(2); }
      });
      ch.setScales([-4, 6], [0, 1]).axes();

      var ptsT = [], ptsC = [];
      for (var i = 0; i <= 200; i++) {
        var x = -4 + 10 * i / 200;
        var dC = Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI);
        var dT = Math.exp(-0.5 * Math.pow((x - mu) / sdT, 2)) / (sdT * Math.sqrt(2 * Math.PI));
        ptsC.push({ x: x, y: Math.min(dC * 1.1, 1) });
        ptsT.push({ x: x, y: Math.min(dT * 1.1, 1) });
      }
      ch.line(ptsC, { color: "var(--series-4)", width: 2.2 });
      ch.line(ptsT, { color: "var(--series-2)", width: 2.2 });
      ch.vline(0, { color: "var(--ink-3)", dash: "4 4" });

      var share = tau > 0 ? S.pnorm(mu / tau) : (mu > 0 ? 1 : 0);
      var msg = "$\\mu/\\sigma$ = <b>" + mu.toFixed(2) + "</b>，$\\tau/\\sigma$ = <b>" +
        tau.toFixed(2) + "</b>：方差比 $R$ = <b>" + R.toFixed(3) + "</b>。";
      msg += "<br>获益者比例 $\\Phi(\\mu/\\tau)$ = <b>" + (100 * share).toFixed(1) + "%</b>。";
      if (tau < 0.005) {
        msg += "<br>$\\tau=0$：方差齐（$R=1$），且人人获益程度相同。";
      } else if (mu > 0) {
        msg += "<br>均值为正 —— 方差比 $R$ 与「<b>人人获益但程度不同</b>」完全相容。";
      } else {
        msg += "<br>均值为零 —— 此时 $R>1$ 才指示<b>定性交互作用</b>（有人获益有人受害）。";
      }
      msg += "<br>换一个 $\\mu$，$R$ 不变，获益者比例可以差很远。";
      read.innerHTML = msg;
    }

    muEl.addEventListener("input", draw);
    tauEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 案例：把第 25 章的账一次算完

**教学构造**。设某药物在携带者中的效应为 $\delta=0.40\sigma$，携带率 $q$ 未知，试验总样本 $N=600$。

**问题 1**：若 $q=0.20$，用全人群 2×2 设计，交互作用的效能是多少？

全人群设计四格，每格 $n=N/4=150$。交互对比的方差 $=4\sigma^2/n$，非中心参数

$$\lambda=\frac{\delta}{\sigma}\sqrt{\frac{n}{4}}=0.40\times\sqrt{37.5}=2.449$$

效能 $=\Phi(\lambda-z_{0.975})=\Phi(2.449-1.960)=\Phi(0.489)=0.687$。

**问题 2**：若改用富集设计，$N=600$ 全用于携带者（两组各 300），效能是多少？

非中心参数 $\lambda=0.40\times\sqrt{300/2}=0.40\times12.247=4.899$。效能 $=\Phi(4.899-1.960)=\Phi(2.939)=0.998$。

**但代价**：要找到 600 名携带者（$q=0.20$），需筛查 $600/0.20=3000$ 人。而全人群设计只需入组 600 人。

**问题 3**：$q$ 要多大，富集才不比全人群费人？

富集需筛查 $600/q$；全人群需入组 600。盈亏平衡 $q=1.0$——**在这个设定下，富集永远更费人**。

**为什么与 25.7 节的 $q=0.25$ 不同？** 因为 25.7 节比较的是「达到同样效能所需的人数」，而这里固定了 $N$。若允许人数变化：

- 全人群达到 80% 效能需 $n=4(z_{0.975}+z_{0.80})^2\sigma^2/\delta^2=4\times7.849/0.16=196.2$ 每格，共 **784.8**；
- 富集需每组 $m=2\times7.849/0.16=98.1$，共 **196.2** 名携带者；$q=0.20$ 时需筛查 **981**。

**981 > 785**，所以 $q=0.20$ 时富集更费人。盈亏平衡在 $q=196.2/784.8=0.25$——与 25.7 节一致。

**结论**：在 $q=0.20$ 这个不算罕见的设定下，富集设计要多筛查 25% 的人，换来的是效能从 0.69 升到 0.998。**这是一笔要付钱的交易，不是免费的午餐。**

---

## 练习

<div class="exercise">
<div class="ex-num">练习 25.1　遗传学基础：Hill 方程与 H–W 平衡</div>
<p><b>(a)</b> 证明：Hill 方程 $Y=X^\gamma/(X^\gamma+\delta^\gamma)$ 不可能同时满足 $Y(1)=0.5$ 与 $Y(2)=1$。</p>
<p><b>(b)</b> 取 $\delta=1$，求使 $Y(2)>0.99$ 的最小整数 $\gamma$。</p>
<p><b>(c)</b> 设 $p(a)=0.4$，写出三种基因型的 H–W 频率；再设 $a$ 对疾病显性（$AA$ 不进试验），求入组者中三种基因型的频率。</p>
<p><b>(d)</b> 若 $a$ 对疾病<b>隐性</b>（$aa$ 不进试验），求入组者中 $P(Aa)$，并与 (c) 比较：哪种选择造成的偏差更大？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $Y(1)=0.5\Rightarrow 1/(1+\delta^\gamma)=0.5\Rightarrow\delta^\gamma=1\Rightarrow\delta=1$（$\gamma>0$）。$Y(2)=1\Rightarrow 2^\gamma/(2^\gamma+\delta^\gamma)=1\Rightarrow\delta^\gamma=0\Rightarrow\delta=0$。矛盾。</p>
<p><b>(b)</b> $\delta=1$：$Y(2)=2^\gamma/(2^\gamma+1)>0.99\Rightarrow 2^\gamma>99\Rightarrow\gamma>\log_2 99=6.63$。最小整数 $\gamma=7$，此时 $Y(2)=128/129=0.99225$。</p>
<p><b>(c)</b> $p=0.4$：$AA=(0.6)^2=0.36$，$Aa=2(0.4)(0.6)=0.48$，$aa=0.16$。显性选择下入组 $=Aa+aa=0.64$（$=1-(1-p)^2$），$P(Aa)=0.48/0.64=0.75$，$P(aa)=0.16/0.64=0.25$。</p>
<p><b>(d)</b> 隐性选择下入组 $=AA+Aa=0.84$（$=1-p^2$），$P(Aa)=0.48/0.84=0.5714$，$P(AA)=0.36/0.84=0.4286$。</p>
<p><b>比较</b>：显性选择把 $P(Aa)$ 从 0.48 抬到 0.75（+0.27）；隐性选择把它抬到 0.5714（+0.09）。<b>显性选择的偏差更大</b>，因为被排除的 $AA$ 在 $p<0.5$ 时是 H–W 下最常见的一类。这与式 (25.4) 的行为一致：$P(Aa)=2p/(1+p)$ 在 $p$ 大时趋近 1。</p>
<p><b>关于 (a)(b) 的意义</b>：「显性/加性/隐性」在生物学上指的是等位基因产物如何共同作用（一个拷贝够不够、两个是否叠加）。Hill 方程是<b>现象学</b>曲线，参数 $\delta,\gamma$ 没有直接的机制含义。用三个参数组去「代表」三种机制，等于假定这三种机制在 $X=0,1,2$ 三点上的<b>数值表现</b>就是它们的全部差别。漏掉的是曲线在三点<b>之间</b>的形状与三点<b>之外</b>的行为——那些都观测不到。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.2　表 25.1–25.3 的可识别性</div>
<p><b>(a)</b> 对表 25.1 与 25.2 分别算 $\kappa$。</p>
<p><b>(b)</b> 若只做一次交叉试验，观测到 24 个应答者与 8 个非应答者。列出所有与这个观测相容的 $(2\times2)$ 表（约束：行合计 24/8，列合计 24/8，且格值为非负整数）。共有几个？</p>
<p><b>(c)</b> 用 (b) 的答案说明：为什么「可识别性」是一个关于<b>数据</b>的概念，而不是关于<b>模型合理性</b>的概念？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> 表 25.1：$p_o=(24+8)/32=1$，$p_e=(24^2+8^2)/32^2=(576+64)/1024=0.625$，$\kappa=(1-0.625)/(1-0.625)=1$。表 25.2：$p_o=(18+2)/32=0.625$，$p_e=0.625$，$\kappa=0$。</p>
<p><b>(b)</b> 设「两次都应答」为 $x$。则「只第一次」$=24-x$，「只第二次」$=24-x$，「两次都不」$=8-(24-x)=x-16$。非负要求：$x\ge16$ 且 $x\le24$。所以 $x=16,17,\ldots,24$，共 <b>9 张表</b>。$x=24$ 是表 25.1，$x=18$ 是表 25.2。</p>
<p><b>(c)</b> 这 9 张表与观测数据<b>完全相容</b>——它们的行合计、列合计都相同，所以任何只看边缘的统计量都分不开它们。但它们的 $\kappa$ 从 0（$x=18$）到 1（$x=24$）不等，对应的生物学故事从「完全随机」到「完全可重复」。<b>数据没有提供区分的信息</b>，所以「可识别性」问的是「数据里有没有这个信息」，与「哪个模型更合理」是两个独立的问题。你可以用先验偏好挑一个模型，但那是<b>推断</b>，不是<b>识别</b>。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.3　交叉试验的自由度</div>
<p><b>(a)</b> 推导 $n$ 位患者、$t$ 种治疗、$t$ 个周期的交叉试验的残差自由度。</p>
<p><b>(b)</b> $t=2$、$n=30$ 时残差自由度是多少？$t=3$、$n=30$ 时呢？</p>
<p><b>(c)</b> Senn 说 $t\ge3$ 时「部分识别是可能的」。用 (b) 的数字说明「部分」在哪里：残差里有多少个待估的交互作用参数？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> 总自由度 $nt-1$。患者 $n-1$，治疗 $t-1$，周期 $t-1$。残差 $=nt-1-(n-1)-2(t-1)=nt-n-2t+2=(t-1)(n-2)$。</p>
<p><b>(b)</b> $t=2,n=30$：$(1)(28)=28$。$t=3,n=30$：$(2)(28)=56$。</p>
<p><b>(c)</b> 患者-治疗交互作用有 $(n-1)(t-1)$ 个参数。$t=2,n=30$ 时是 29 个，而残差只有 28 个自由度——<b>参数比数据多</b>，不可识别。$t=3,n=30$ 时是 $29\times2=58$ 个，残差 56 个——仍然不够！</p>
<p>所以「部分识别」不是指「参数个数少于残差自由度」。它指的是：在 $t\ge3$ 时，交互作用的结构（例如「是否存在任何交互作用」这个单一假设）可以被检验，因为残差自由度 $(t-1)(n-2)$ 超过了「患者数」这个维度。但<b>完全识别</b>（估出每一个 $(n-1)(t-1)$ 参数）仍然需要患者-治疗组合的完全重复——Senn 在同一段末尾明确说了这一点。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.4　式 (25.2) 的恒等式</div>
<p><b>(a)</b> 用 $\bar Y=(2.0,4.0,7.0)$ 验证式 (25.2)：分别算加权平方对比之和与组间平方和。</p>
<p><b>(b)</b> 证明一般情形：对任意 $\bar Y_0,\bar Y_1,\bar Y_2$，有
$$\frac{(\bar Y_2-\bar Y_0)^2}{2}+\frac{(2\bar Y_1-\bar Y_0-\bar Y_2)^2}{6}=\sum_{i=0}^{2}(\bar Y_i-\bar{\bar Y})^2$$</p>
<p><b>(c)</b> 这个恒等式对「两个对比都检验」这个做法有什么含义？如果两个对比不正交，恒等式还成立吗？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> 线性对比 $=7-2=5$，平方 $/2=12.5$。二次对比 $=2(4)-2-7=-1$，平方 $/6=0.16667$。和 $=12.6667$。均值 $=13/3=4.3333$，离差 $-2.3333,-0.3333,2.6667$，平方和 $=5.4444+0.1111+7.1111=12.6667$ ✓。</p>
<p><b>(b)</b> 展开右边：$\sum\bar Y_i^2-\frac{1}{3}(\sum\bar Y_i)^2$。展开左边：$\frac{1}{2}(\bar Y_2^2-2\bar Y_0\bar Y_2+\bar Y_0^2)+\frac{1}{6}(4\bar Y_1^2+\bar Y_0^2+\bar Y_2^2-4\bar Y_0\bar Y_1-4\bar Y_1\bar Y_2+2\bar Y_0\bar Y_2)$
$=\bar Y_0^2(\frac12+\frac16)+\bar Y_1^2(\frac46)+\bar Y_2^2(\frac12+\frac16)+\bar Y_0\bar Y_2(-\frac{2}{2}+\frac{2}{6})+\bar Y_0\bar Y_1(-\frac46)+\bar Y_1\bar Y_2(-\frac46)$
$=\frac23(\bar Y_0^2+\bar Y_1^2+\bar Y_2^2)-\frac23(\bar Y_0\bar Y_1+\bar Y_1\bar Y_2+\bar Y_0\bar Y_2)$。
而右边 $=\sum\bar Y_i^2-\frac13[\sum\bar Y_i^2+2\sum_{i<j}\bar Y_i\bar Y_j]=\frac23\sum\bar Y_i^2-\frac23\sum_{i<j}\bar Y_i\bar Y_j$。相等 ✓。</p>
<p><b>(c)</b> 恒等式说明这两个正交对比把组间变异<b>完整分解</b>，没有剩余。所以「两个对比都检验」与「一个 2 自由度 F 检验」在<b>信息内容</b>上是等价的——差别只在临界域的形状（方 vs 圆）。若两个对比不正交，恒等式<b>不成立</b>：加权平方和会小于组间平方和，因为有一部分变异被两个对比的<b>重叠</b>吃掉了（实际上会重复计算，所以可能大于）。这也是为什么表 25.6 要把六个对比配成三对正交对。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.5　图 25.5 与图 25.6 的三个临界值</div>
<p><b>(a)</b> 验证：圆半径 $\sqrt{\chi^2_{2,0.95}}=2.4477$。</p>
<p><b>(b)</b> 验证：$\alpha=1-\sqrt{0.95}=0.02532$ 时，$z_{1-\alpha/2}=2.2365$。</p>
<p><b>(c)</b> 若有人坚持用 $z=1.96$ 做两个独立的 5% 检验，实际 Ⅰ 类错误是多少？</p>
<p><b>(d)</b> 三个临界域（圆、1.96 的竖条、2.236 的方）哪个「更保守」？这个问法为什么本身有问题？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $\chi^2_{2,0.95}=5.99146$，$\sqrt{}=2.44775$。因为 $\chi^2_2$ 就是两个独立标准正态的平方和，所以「圆外」= $Z_1^2+Z_2^2>5.99146$ = 「半径超过 2.44775」。</p>
<p><b>(b)</b> $\alpha=0.025321$，$\alpha/2=0.0126605$，$z=\Phi^{-1}(0.9873395)=2.2365$ ✓。</p>
<p><b>(c)</b> $1-(0.95)^2=1-0.9025=0.0975$。<b>9.75%，接近名义值的两倍。</b></p>
<p><b>(d)</b> 三个临界域的面积<b>都是 5%</b>（前两个按定义，第三个由 (c) 的构造保证——不，第三个 2.236 的方也是 5%，因为 $\alpha$ 就是按这个解出来的）。所以「谁更保守」这个问法本身有问题：它们的 Ⅰ 类错误相同。真正的差别是<b>形状</b>——方在坐标轴上更容易拒绝，圆在对角线上更容易拒绝。哪个「更好」取决于备择假设的形状，而那是未知的。这正是 Senn 说「两个都检验是坏主意」的理由：不是因为它不保守，而是因为它把功效摊到了一个先验上不可能的维度（二次对比）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.6　线性对比的权重</div>
<p><b>(a)</b> 用式 (25.A.4) 算 $p=0.7$ 时的三个权重，并验证它们之和为 0。</p>
<p><b>(b)</b> 在什么 $p$ 处，$w_{Aa}=0$？此时线性对比退化成什么？</p>
<p><b>(c)</b> Senn 说 $p>0.5$ 后杂合子组权重变负，理由是「不确定性较大的便是 $A$ 的效应」。用 (a) 的数字解释这句话：$p=0.7$ 时，$Aa$ 组在估计什么？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $w_{AA}=-2(0.3)=-0.6$，$w_{Aa}=2(1-1.4)=-0.8$，$w_{aa}=2(0.7)=1.4$。和 $=-0.6-0.8+1.4=0$ ✓。</p>
<p><b>(b)</b> $2(1-2p)=0\Rightarrow p=0.5$。此时退化为 $(-1,0,1)$——只用两个纯合子组。</p>
<p><b>(c)</b> $p=0.7$ 时，$aa$ 组占 $0.49$、$Aa$ 占 $0.42$、$AA$ 占 $0.09$。<b>$AA$ 组太少了</b>，单靠它估计 $A$ 的效应噪声极大。而 $Aa$ 组里每个个体都带一个 $A$，所以它成了估计「$A$ 相对于 $a$ 的效应」的主要信息来源——但方向与 $aa$ 相反，所以权重为负。用一句话说：<b>权重衡量的是「这一组携带了多少关于斜率的信息」，不是「这一组携带了哪个等位基因」。</b></p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.7　方差乘子与富集设计</div>
<p><b>(a)</b> 推导隐性模型的方差乘子 $\frac{1}{p^2}+\frac{1}{1-p^2}$，并求它的最小值与取到最小值的 $p$。解释为什么这个 $p$ 使两组「同样常见」。</p>
<p><b>(b)</b> 显性模型的最优 $p$ 是多少？用对称性论证。为什么线性与通用对比的最小乘子是 8 而不是 4？</p>
<p><b>(c)</b> 用 25.7 节的设定，求 $q=0.10$ 时富集设计需筛查多少人（以 $\sigma^2/\delta^2$ 为单位），与全人群设计比较。</p>
<p><b>(d)</b> 证明富集的盈亏平衡点是 $q=1/4$（用一般形式）。Senn 说富集的动机是「格外罕见的等位基因」——用 (c)(d) 说明这个动机与算术<b>方向相反</b>。</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> 隐性对比：$aa$ 组 vs $(AA+Aa)$ 组。$aa$ 组人数 $Np^2$，合并组 $N(1-p^2)$。两组独立，差的方差 $=\sigma^2/N\cdot[1/p^2+1/(1-p^2)]$。令 $f(p)=1/p^2+1/(1-p^2)$，$f'(p)=-2/p^3+2p/(1-p^2)^2=0\Rightarrow(1-p^2)^2=p^4\Rightarrow p^2=1/2\Rightarrow p=1/\sqrt2$，此时 $f=4$。$p^2=1/2$ 意味着 $P(aa)=1/2$，合并组也是 $1/2$——<b>两组人数相等</b>，而固定总人数时 $1/n_1+1/n_2$ 在 $n_1=n_2$ 处最小。</p>
<p><b>(b)</b> 由对称性（$p\leftrightarrow1-p$），显性最优在 $p=1-1/\sqrt2=0.2929$。线性对比在 $p=0.5$ 处是 $(-1,0,1)$，乘子 $=1/0.25+0+1/0.25=8$；通用对比 $=1/(1-p)^2+1/p^2$ 在 $p=0.5$ 处 $=4+4=8$。两者都只用两个纯合子组，而它们在 $p=0.5$ 时各占 1/4，比隐性/显性最优时的 1/2 少一半，所以方差大一倍。<b>4 是「两组各占一半」才能达到的下限。</b></p>
<p><b>(c)</b> 富集需 $31.40/0.10=314.0$；全人群需 125.58。<b>富集多花 2.5 倍。</b></p>
<p><b>(d)</b> 全人群：交互对比方差 $4\sigma^2/n$，要等于 $(\sigma/\delta)^2(z_\alpha+z_\beta)^2$，得每格 $n=4(z_\alpha+z_\beta)^2\sigma^2/\delta^2$，四格共 $16(z_\alpha+z_\beta)^2\sigma^2/\delta^2$。富集：每组 $m=2(z_\alpha+z_\beta)^2\sigma^2/\delta^2$，两组共 $4(z_\alpha+z_\beta)^2\sigma^2/\delta^2$，需筛查 $2m/q$。平衡：$4(z_\alpha+z_\beta)^2/q=16(z_\alpha+z_\beta)^2\Rightarrow q=1/4$ ✓。</p>
<p><b>方向相反</b>：$q$ 越小（越罕见），$2m/q$ 越大，富集越费人——而「罕见」正是富集的动机。这个矛盾在一种情形下会消失：若非携带者的数据不只是「效应为零」而是<b>污染估计</b>（例如他们会出现与治疗无关的恶化），那么全人群设计的 $n$ 会爆炸，富集才可能翻盘。25.7 节的推导已经假定效应只存在于携带者中，所以那种「抵消」已经算进去了。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.8　诊疗一体化的经济学</div>
<p><b>(a)</b> 用式 (25.5)–(25.8) 算 $\theta=0.3$、$\phi=0.25$ 时的 $B_n$、$B_t$、$B_t-B_n$。</p>
<p><b>(b)</b> 验证：在 $\phi\le\theta$ 约束下，$B_t-B_n$ 的最大值是 $0.25$，在 $\theta=0.5$ 处取到。</p>
<p><b>(c)</b> 若原净收入 $R=800$，$\theta=0.3$，求维持收入所需的新价格。</p>
<p><b>(d)</b> Senn 说「药物遗传学可能不是解药，而是问题的一部分」。用 (b)(c) 的数字构造一句支持这个判断的话，并指出这个论证<b>依赖</b>哪个假设。</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $B_n=0.3$。$B_t=(1-0.3)(0.25)+0.3=0.175+0.3=0.475$。差 $=0.175$。（验算：$(1-\theta)\phi=0.7\times0.25=0.175$ ✓。）</p>
<p><b>(b)</b> $B_t-B_n=(1-\theta)\phi\le(1-\theta)\theta$（因为 $\phi\le\theta$）。$(1-\theta)\theta$ 是开口向下的抛物线，顶点在 $\theta=1/2$，值 $1/4$。</p>
<p><b>(c)</b> $R/\theta=800/0.3=2666.67$。涨价 $1866.67$，即 <b>233%</b>。</p>
<p><b>(d)</b> 例：「即便检测完美、免费，收益上限也只有 0.25 个单位；而 $\theta=0.3$ 时价格要涨 233%。所以诊疗一体化不是降低成本，而是把成本从开发端转移到了定价端——它可能<b>加剧</b>而非缓解成本螺旋。」</p>
<p><b>依赖的假设</b>：$\phi\le\theta$（即 $D_1$ 在平均意义上达不到 $D_2$ 的标准就走不到三期）。如果这个假设不成立——例如 $D_1$ 的平均疗效本来就优于 $D_2$——那么 $(1-\theta)\phi$ 可以接近 $1-\theta$，收益上限提高到接近 1，结论反转。<b>Senn 自己明确说这是「实践中我们可能会有」的关系（式 25.9），不是逻辑必然。</b></p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.9　NNT 与时间</div>
<p><b>(a)</b> 用 $\lambda_E=0.3173$、$\lambda_P=0.2579$，算 $t=2$ 与 $t=12$ 周的 NNT。</p>
<p><b>(b)</b> 推导 NNT 最小的时刻 $t^*=\ln(\lambda_E/\lambda_P)/(\lambda_E-\lambda_P)$。</p>
<p><b>(c)</b> 证明 $t\to0$ 与 $t\to\infty$ 时 NNT 都趋于无穷。</p>
<p><b>(d)</b> 用这个结果解释：为什么「NNT = 25」这个数字<b>不能</b>被解读为「每 25 人只有 1 人受益」？</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $t=2$：$p_E=1-e^{-0.6346}=0.4698$，$p_P=1-e^{-0.5158}=0.4030$，差 $0.0668$，NNT $=14.97$。$t=12$：$p_E=1-e^{-3.8076}=0.9778$，$p_P=1-e^{-3.0948}=0.9547$，差 $0.0231$，NNT $=43.38$。</p>
<p><b>(b)</b> 令 $g(t)=e^{-\lambda_Pt}-e^{-\lambda_Et}$（NNT 的分母）。$g'(t)=-\lambda_Pe^{-\lambda_Pt}+\lambda_Ee^{-\lambda_Et}=0\Rightarrow\lambda_Ee^{-\lambda_Et}=\lambda_Pe^{-\lambda_Pt}\Rightarrow\ln(\lambda_E/\lambda_P)=(\lambda_E-\lambda_P)t\Rightarrow t^*=\ln(\lambda_E/\lambda_P)/(\lambda_E-\lambda_P)$。</p>
<p><b>(c)</b> $t\to0$：$e^{-\lambda t}\approx1-\lambda t$，$g(t)\approx(\lambda_E-\lambda_P)t\to0$，NNT $\to\infty$。$t\to\infty$：两个指数都 $\to0$，但 $e^{-\lambda_Pt}$ 衰减更慢，$g(t)\approx e^{-\lambda_Pt}\to0$，NNT $\to\infty$。</p>
<p><b>(d)</b> 因为「NNT = 25」只是「在 8 周这个时点上，两个累积愈合率相差 4%」的倒数。它不告诉你：(i) 最终是否所有人都会愈合（如果是，真正的 NNT 是无穷）；(ii) 是否每个人都愈合得更快（如果是，真正的 NNT 是 1）。<b>同一个数字，三种决策含义。</b>「每 25 人 1 人受益」这个解读假定了「受益」是一个<b>全或无</b>的、与时间无关的属性——而这个假定既没有被数据支持，也不符合「愈合需要时间」这个常识。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.10　方差差异的边界</div>
<p><b>(a)</b> 证明：恒定效应（$\tau=0$）必然导致方差齐性（$R=1$）。</p>
<p><b>(b)</b> 证明反过来不成立：构造一个 $\tau>0$ 但 $\mu=0$ 的例子，说明此时 $R>1$ 且「获益者比例」是 50%。</p>
<p><b>(c)</b> 用 $\mathrm{SE}(\ln R)\approx\sqrt{4/(n-1)}$ 估算：每组 $n=300$，检测 $R=1.15$ 的效能是多少？</p>
<p><b>(d)</b> 有人说「那些综述只找到些许方差差异，说明应答变异很小」。用 (c) 指出这句话的错误。</p>
<details><summary>展开答案</summary>
<div>
<p><b>(a)</b> $\tau=0$ 时所有患者的真实效应都是 $\mu$，治疗组方差 $=\sigma^2+0=\sigma^2=$ 对照组方差，$R=1$ ✓。</p>
<p><b>(b)</b> 取 $\mu=0$、$\tau=0.5\sigma$。$R=1+0.25=1.25>1$。获益者比例 $=\Phi(0/0.5)=0.5$。此时方差差异<b>确实</b>指示定性交互作用（一半人获益、一半人受害），而不是「人人获益程度不同」。</p>
<p><b>(c)</b> $\mathrm{SE}=\sqrt{4/299}=0.1157$。$\ln(1.15)=0.1398$。效能 $=\Phi(0.1398/0.1157-1.96)=\Phi(1.208-1.96)=\Phi(-0.752)=0.226$。<b>只有 22.6%。</b></p>
<p><b>(d)</b> 错在把「没检出」当成「不存在」。$n=300$ 时检测 15% 的方差比只有 23% 效能——即便真实存在 $R=1.15$，也有 77% 的概率漏掉。「些许差异」是<b>这项研究的分辨率</b>，不是<b>现象的大小</b>。要区分这两者，必须报告效能或置信区间，而不只是 P 值。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 药物遗传学 | pharmacogenetics | 本章统一用这个词指「遗传变异所致的治疗效应差异」 |
| 药物基因组学 | pharmacogenomics | Senn 说两者「往往互换使用，确切定义仍属难求」 |
| 个体化医学 | personalized medicine | 与「精准医学」「高清晰医学」并列，Senn 说难看出区别 |
| 精准医学 | precision medicine | Collins & Varmus 2015 |
| 高清晰医学 | high-definition medicine | Torkamani et al. 2017 |
| 基因座 | locus（复数 loci） | 染色体上的一个位置；对应统计学「因子」 |
| 等位基因 | allele | 某位置上的一个变体；对应统计学「水平」 |
| 基因型 | genotype | 遗传密码上的特定变体 |
| 表型 | phenotype | 躯体表现上的特定变体 |
| 纯合子 | homozygous | 两个等位基因相同 |
| 杂合子 | heterozygous | 两个等位基因不同 |
| 常染色体显性遗传 | autosomal dominant inheritance (ADI) | 一个拷贝即表达 |
| 常染色体隐性遗传 | autosomal recessive inheritance (ARI) | 两个拷贝才表达 |
| 外显率 | penetrance | 二分类表型出现的概率 |
| Hardy–Weinberg 平衡 | Hardy–Weinberg equilibrium | 无限大、随机交配、无选择、无突变 |
| 基因型分值 | genotypic score | 携带某等位基因的拷贝数 0/1/2 |
| 对比 | contrast | 权重和为 0 的线性组合 |
| 方差乘子 | variance multiplier | $\mathrm{Var}=\sigma^2/N\times$ 该因子 |
| 定性交互作用 | qualitative interaction | 效应方向在患者间相反（Gail & Simon 1985） |
| 定量交互作用 | quantitative interaction | 效应方向相同但大小不同 |
| 患者-治疗交互作用 | patient-by-treatment interaction | 表 25.4 的来源 C |
| 患者内误差 | within-patient error | 表 25.4 的来源 D |
| 可识别性 | identifiability | 数据里有没有区分模型的信息 |
| 重复交叉 | replicated cross-over | 每种治疗至少两个时段 |
| 基本估计量 | basic estimator | 每位患者的治疗差值（Senn 2002） |
| 综合检验 | omnibus test | 检验「是否存在任何交互作用」 |
| 富集设计 | enrichment design | 对特定基因型过度取样 |
| 诊疗一体化 | theranostics | 诊断 + 治疗组合；Senn 戏称 diapeutics |
| 导入期 | run-in period | 随机化前筛选依从性 |
| 需治数 | number needed to treat (NNT) | 绝对风险差的倒数 |
| 二分狂热 | dichotomia | Senn 自造的词，指对连续变量二分化的执念 |
| 基线差值 | change from baseline | 第 3、7 讲讨论过的问题 |
| 均值回归 | regression to the mean | 基线差值二分法的第一条问题 |
| 受试者内变异 | within-subject variation | 常被忽视，导致应答变异被高估 |
| 错误发现率 | false discovery rate (FDR) | 第 10 讲；与微阵列的多重性同源 |
| 微阵列 | microarray | 九十年代的高通量技术 |
| 全基因组关联研究 | genome-wide association study (GWAS) | Lambert & Black 2012 批评其数据整理替代设计 |
| 板效应 | plate effect | 实验材料造成的、常强于遗传信号的假信号 |
| 细胞色素 P450 2D6 | cytochrome P450 2D6 (CYP2D6) | 代谢许多药物，高度多态 |
| 药代动力学交互 | pharmacokinetic interaction | 身体对药物做了什么 |
| 药效动力学交互 | pharmacodynamic interaction | 药物对身体做了什么 |
| 治疗药物监测 | therapeutic drug monitoring (TDM) | 代谢型交互的常规解法 |
| 磺脲类 | sulphonylureas | 单基因糖尿病可改用它替代胰岛素 |
| 质子泵抑制剂 | proton pump inhibitor (PPI) | 艾司奥美拉唑属此类 |
| 糜烂性食管炎 | erosive esophagitis (EE) | Nexium 例子的适应证 |
| 幽门螺杆菌 | Helicobacter pylori | 溃疡的常见致病因子 |
| 优势比 | odds ratio | 2×2 表的关联度量 |
| McNemar 检验 | McNemar test | 配对二分数据的边缘对称性检验 |
| Fisher 精确检验 | Fisher exact test | 2×2 表的关联性检验 |
| 一致性 | agreement | $\kappa$ 度量的是超出偶然的一致 |

---

## 易错点

- **把「基因座」和「等位基因」混用。** 前者是位置（因子），后者是变体（水平）。混用会导致「基因型分值」的定义出错：分值数的是**拷贝数**，不是「有几个基因」。

- **以为 H–W 平衡是自然界的定律。** 它是**无选择、随机交配、无限大、无突变**四条假设下的结论。临床试验的入组本身就是一种选择，式 (25.4) 就是它的后果。Senn 绕开它的条件是「交互作用关乎代谢而非疾病过程」——这个条件不总成立（多效性）。

- **把表 25.1 与表 25.2 的差别当成「数据不同」。** 两表的**边缘完全相同**（24/8）。差别在**联合分布**，而一次交叉试验观测不到联合分布。这就是「可识别性」的意思。

- **以为「重复交叉试验」能定位基因。** 它做的是**综合检验**（omnibus test），能排除不适用的适应证-治疗组合，但不能告诉你「是哪个基因」。Senn 明确说：确认存在患者-治疗交互作用之后，「我们仍然面临这样的任务：找出究竟是哪些基因在起作用」。

- **把「患者-治疗交互作用是基因-治疗交互作用的上界」理解成「基因不重要」。** 上界的意思是：如果前者小，后者更小。它是一个**排除**工具，不是**度量**工具。

- **以为 $t\ge3$ 时残差自由度多就能估出交互作用。** 交互作用有 $(n-1)(t-1)$ 个参数，残差只有 $(t-1)(n-2)$ 个自由度——**参数永远比数据多**。部分识别指的是「某个单一假设可检验」，不是「每个参数可估」。完全识别仍要求完全重复。

- **以为式 (25.2) 的恒等式是巧合。** 它是**正交对比**的性质：两个正交单位对比把组间变异完整分解。若对比不正交，恒等式不成立。这也是表 25.6 要把六个对比配成三对正交对的原因。

- **把图 25.5 的 1.96 当成错误。** 它不是错误——图 25.5 比的是「单方向 5%」与「联合 5%」，1.96 正是单方向 5% 的临界值。图 25.6 的 2.236 才是「两个方向各 2.5%」。**两张图在比不同的东西**，不是同一件事的两种画法。

- **以为两个 5% 检验的联合 Ⅰ 类错误是 5%。** 是 $1-0.95^2=9.75\%$。要控制到 5%，每个检验必须用 $\alpha=1-\sqrt{0.95}=0.0253$，临界值 2.236。

- **以为「两个对比都检验」比「只检验线性」更保守。** 在同样的 5% 水平下，两者**一样保守**（面积相同），但形状不同。「两个都检验」的问题是**低效**：它把一半功效花在二次对比上，而二次对比在先验上几乎不可能有信号。

- **把技术附录的权重 $(-2(1-p),2(1-2p),2p)$ 当成「三组的相对重要性」。** 它们是**回归斜率的信息权重**，衡量的是「这一组携带了多少关于斜率的信息」。所以 $w_{Aa}$ 会在 $p>0.5$ 后变负——不是因为杂合子「不重要」，而是因为它成了 $A$ 的主要载体。

- **以为方差乘子的最小值总是 4。** 只有显性/隐性的**最优点**才能到 4。线性和通用对比的最低值是 8。而且这还是「已经知道真实模型」时的下限。

- **以为富集设计总是省人。** 只在 $q>1/4$ 时省。而富集的动机（罕见等位基因）恰恰是 $q$ 小的情形。

- **把 Senn 对诊疗一体化的批评当成「检测无用」。** 他的条件是两条：检测要能分类，**且分类要能改变治疗选择**。很多生物标志物满足第一条不满足第二条。

- **把「NNT = 25」当成「每 25 人 1 人受益」。** NNT 是「某个时点上两个累积概率之差的倒数」，它依赖时点、依赖对照、依赖结局定义。同一个试验换个时点，NNT 从 21 变 13。

- **以为 NNT 越小越好。** 在 Nexium 例子里，NNT 在 $t^*=3.49$ 周取最小值 13.15，向两侧都趋于无穷。所以「最小 NNT」只是「两个累积曲线分离最快的时刻」，不是「疗效最好」。

- **把方差差异的「些许」当成「变异很小」。** 检测 20% 的方差比，每组 200 人只有 25% 效能。**没检出 ≠ 不存在。**

- **以为方差差异能直接读出「获益者比例」。** 只有在**均值为零**时，方差差异才指示定性交互作用。均值不为零时，同一方差比可以对应 50% 到 99% 的获益者比例。

- **把 Senn 的批评当成「药物遗传学没用」。** 他自己给了两个正面例子（单基因糖尿病、溃疡），并说「我的立场并不是认为个体化医学全无用武之地，而是认为朴素的分析夸大了它的用武之地」。

- **忽略「作者观点」与「领域共识」的界线。** 本章大量内容是 Senn 的**个人判断**（对 FDA 的批评、对富集的不看好、对诊疗一体化经济学的怀疑），不是领域共识。读的时候要分清哪些是可复算的数字，哪些是立场。

---

## 原书问题记录

**#87　25.2.5 说图 25.8 的纵轴是对数尺度，但图实际是线性轴**

原文（印刷页 559）：「In short, the variances of contrasts to estimate gene-by-treatment interactions are likely to be high. The lowest values achievable are $4/N$ … Note, however, that the vertical scale on Figure 25.8 is **logarithmic** and the situation can be very much worse than this.」

核对（PDF 印刷页 558 逐点测量刻度线的纵坐标）：

| 刻度 | 纵坐标（PDF 点） | 与前一刻度的间距 |
|---|---|---|
| 0 | 372.4 | — |
| 5 | 316.4 | 56.0 |
| 10 | 260.3 | 56.1 |
| 15 | 204.3 | 56.0 |
| 20 | 148.3 | 56.0 |
| 25 | 92.2 | 55.9 |

**等间距。** 若是对数轴，0 与 5 之间应当是无穷远（$\log0$ 无定义），或者至少间距极不均匀。这张图是**线性轴**。

**为什么这不是小事**：正文的论证需要对数轴。线性轴在 25 处截断，而乘子在 $p$ 接近 0 或 1 时可以到 100 以上（本讲复算：$p=0.01$ 时隐性乘子约 10000）。**这些值在图上一个都看不见。** Senn 说「情形可能比这糟糕得多」，但图**没有**把「糟糕得多」画出来——恰恰相反，图把最糟的部分裁掉了。

**同时核对**：图上曲线与本节公式**逐点一致**（$p=0.5$ 处线性与通用都在 8、显性与隐性交于 5.33；$p=0.2$ 处约 12.5 / 4.34 / 26.0 / 26.6）。所以**数据是对的，只有轴标签的说明错了**。

**#88　25.2.2 的自由度分解漏掉了一个约束，但结论仍然成立**

原文（印刷页 550）：「在 $n$ 位患者、$t$ 种治疗、$t$ 个周期的交叉试验中，$nt-1$ 个自由度可分解为患者的 $n-1$，以及治疗与周期各自的 $t-1$。这样留给误差的自由度为 $nt-n-2t+2$。若 $t=2$，自由度降为 $n-2$，少于患者人数。然而若 $t\ge3$，则即便是中等规模的试验，其残余自由度也超过患者人数，这意味着部分识别是可能的。」

核对：代数正确，$nt-1-(n-1)-2(t-1)=nt-n-2t+2=(t-1)(n-2)$ ✓。$t=2$ 时 $=n-2$ ✓。$t\ge3$ 且 $n>4$ 时 $(t-1)(n-2)>n$ ✓。

**但「残差自由度超过患者人数意味着部分识别是可能的」这一步是跳跃的。** 交互作用有 $(n-1)(t-1)$ 个参数，残差只有 $(t-1)(n-2)$ 个自由度；$t=3,n=30$ 时是 58 个参数对 56 个自由度——**参数仍然比数据多**。真正的论证需要说清「部分」指的是什么：是「某个单一假设（例如交互作用方差为零）可检验」，不是「每个交互作用参数可估」。Senn 在同一段末尾补了一句「完全识别仍需要患者-治疗组合的完全重复」，但读者容易把前面的「部分识别」读成「可以估出来」。**记录在此，供读者注意这个跳步。**

**#89　表 25.7 的文献出处列了两条不相关的文献**

原文（印刷页 563 表 25.7 的 Source）：「Based on Food and Drug Administration (2013). Paving the Way for Personalized Medicine… **Freund, R. J. (1971). Mathematical Statistics (Second ed.): Prentice Hall.**」

核对：Freund (1971) 是 25.2.1 节引用的**双向方差分析教材**（Senn 回忆本科一年级时读到的那本），与表 25.7 的内容（FDA 的无效百分比）**毫无关系**。这显然是排版时把两条来源混在了一起。**排版事故，不影响内容。**

---

## 复习清单

- [ ] 我能说出基因座与等位基因分别对应统计学里的哪个词，并解释为什么这个类比有用。
- [ ] 我能写出 H–W 平衡下三种基因型的概率，并列出它的四条假设。
- [ ] 我能推导式 (25.4)，并说明 $p=0.9$ 时杂合子被抬到 94.7% 意味着什么。
- [ ] 我能证明 Hill 方程不能同时满足 $Y(1)=0.5$ 与 $Y(2)=1$，并说出这对「显性/加性/隐性」的解读意味着什么。
- [ ] 我能用表 25.1–25.3 说明一次交叉试验为什么原理上分不清「稳定偏好」与「随机波动」。
- [ ] 我能算出表 25.1 与 25.2 的 $\kappa$，并解释为什么边缘相同而 $\kappa$ 差这么多。
- [ ] 我能复述表 25.4 的四类变异来源，并说出平行组、交叉、重复交叉各能识别哪些。
- [ ] 我能推导交叉试验的残差自由度，并说明为什么 $t=2$ 时 C 与 D 完全不可分。
- [ ] 我能解释「患者-治疗交互作用是基因-治疗交互作用的上界」的两层含义。
- [ ] 我能说出重复交叉设计的优点（D 被彻底剔除遗传成分）与缺点（C 反映整个基因组）。
- [ ] 我能写出表 25.6 的六种对比及其方差乘子，并验证式 (25.2) 的恒等式。
- [ ] 我能说清图 25.5 与图 25.6 各自在比什么，以及为什么 1.96 与 2.236 不是矛盾。
- [ ] 我能解释为什么「两个对比都检验」是低效的，而不只是「不保守」。
- [ ] 我能推导技术附录的线性对比权重，并说明 $w_{Aa}$ 为什么在 $p>0.5$ 后变负。
- [ ] 我能算出四个方差乘子的最小值，并说出显性/隐性最优 $p$ 的解析形式。
- [ ] 我能算出富集设计的盈亏平衡携带率，并解释为什么它与富集的动机方向相反。
- [ ] 我能推导式 (25.5)–(25.9)，并算出 $\phi\le\theta$ 下收益差的上限。
- [ ] 我能说出检测有意义的两个条件，并举例说明「满足第一条不满足第二条」的生物标志物。
- [ ] 我能列出基线差值二分法的五条问题，并说明第五条为什么是概念性的。
- [ ] 我能说出 FDA 表 25.7 的四条批评，并指出哪一条是「以子之矛」的论证。
- [ ] 我能用 Nexium 的例子说明同一个 NNT 如何对应「无穷」与「1」两个相反结论。
- [ ] 我能推导 NNT 最小的时刻，并解释为什么向两侧都趋于无穷。
- [ ] 我能证明「恒定效应蕴含方差齐性」而反过来不成立。
- [ ] 我能估算检测 20% 方差比所需的样本量，并说明「没检出 ≠ 不存在」。
- [ ] 我能区分本章的**作者观点**（对 FDA 的批评、对诊疗一体化的怀疑）与**可复算的数字**。
- [ ] 我能说出 Senn 给的两个正面例子（单基因糖尿病、溃疡），并解释溃疡例子为什么反而支持他的怀疑。

---

> **下一讲**：第 25 章是第二部分「统计学议题」的最后一章，也是全书正文的终点。印刷页 569 之后是**技术附录 25.A**（本讲已在 25.5.7 节复算）与**术语表**（Glossary，印刷页 571 起）。
>
> 回到全书的结构看：第 6–25 章这二十个「可辩与争议的主题」，其实反复在问同一个问题——**我们到底知道什么，以及我们是怎么知道的**。第 9 讲的亚组、第 10 讲的多重性、第 23 讲的安全性信号、第 25 讲的应答者，用的都是同一套关于「可识别性」的论证。Senn 在 25.2.2 节说「这一切都极其显然」，然后用了整章来说明为什么同行们不这么看——这大概是全书最诚实的一句话。
>
> 若想回顾，[第 8 讲](08-treatment-effects.html)的 NNT 部分与[第 9 讲](09-subgroups.html)的亚组效能，是本章最直接的两个前驱。
