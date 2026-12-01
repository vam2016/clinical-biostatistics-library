# 第 14 章　依赖性删失

## 学习目标

读完这一讲，你应该能够：

1. 说清**独立删失**（independent / non-informative censoring）的确切含义——删失者在删失时刻能代表同一时刻仍在风险中、协变量取值相同的人；
2. 举出三类典型的**依赖性删失**（dependent / informative censoring）：因毒性退出、因无效而改用补救治疗、因病情恶化而退出；
3. 解释为什么**依赖性删失无法由观测数据识别**（Tsiatis 1975），并说明"检验独立删失"这句话为什么在逻辑上不成立；
4. 用 ACTG 175 试验的 1902 个删失（933 行政 + 283 毒性 + 380 退出）说明"从研究背景判断"是什么意思；
5. 说出两种可用的诊断：删失指示变量对协变量的 logistic 回归、风险评分对删失评分的散点图；
6. 写出并执行**两个极端分析**：把所有删失当事件（最坏情形）、把所有删失推到最长事件时间（最好情形），并解释它们为什么给出结论的**上下界**；
7. 写出 Siannis–Copas–Lu 的 Weibull 敏感性模型，说明 $\phi$ 是 $T$ 与 $C$ 相关的**上界**、通常取 $(-0.3,0.3)$；
8. 写出敏感性指数 (14.1) $B(x_0)$，说明它只通过**删失评分** $\hat\beta_c'x_0$ 依赖协变量，并解释为什么删失风险最大时最敏感；
9. 写出中位生存时间相对减少的近似 (14.2) $1-\exp\{-\hat\gamma^{-1}B(x_i)\}$，并复述例 14.1 的三个读数（删失评分 1.5 约 0%、2.2 约 30%、$\ge3.0$ 超过 50%）；
10. 说明**正相关导致生存率高估、负相关导致低估**的方向，并用肝移植例子解释（重病患者更早移植 → 更早删失 → 若不校正会高估生存）；
11. 写出 IPCW 的基本恒等式：权重 $w_i(t)=1/\hat S_{ci}(t)$，加权偏似然 (14.4)；
12. 写出删失模型 (14.3)、(14.5)、(14.6)，说明 $\lambda_c=\exp(-\mu_c/\sigma_c)$、$\gamma_c=1/\sigma_c$、$\beta_{cj}=-\alpha_{cj}/\sigma_c$；
13. 解释**稳定化权重** $\hat S_{KM}(t)/\hat S_{ci}(t)$ 为什么改变数值稳定性却不改变参数估计；
14. 复述例 14.2 的计数过程格式与权重（0.94/0.82/0.75 → 1.064/1.220/1.333），以及例 14.3 的结论（6 个月生存率 77% vs 65%；UKELD 每单位 +17%）。

## 先修检查

- 第 1 讲：删失机制、风险函数、生存函数；
- 第 2 讲：Kaplan–Meier、Greenwood、log-rank；
- 第 3 讲：Cox 模型、偏似然；
- 第 5 讲：Weibull 模型、AFT 与 PH 的参数化、对数线性形式；
- 第 13 讲：计数过程、强度、三明治方差——本章 14.3 节完全建立在它上面；
- 基础：条件概率、指数与对数运算、简单的线性代数。

> **一句话路线图**：14.1 说明"依赖删失是什么、为什么看不出来"；14.2 给出**不建模**的应对——两个极端分析与一个敏感性参数 $\phi$；14.3 给出**建模**的应对——先建删失模型，再用逆概率加权把删失"还原"成独立的情形。

> **本章的贯穿问题**：前面十三章的所有方法都默认"删失是独立的"。可现实中，越是病重的人越容易退出、越容易改用别的治疗、越容易被优先移植——**删失本身携带了预后的信息**。问题是：这种信息**无法从数据中检验**。那么我们还能做什么？答案是两条路：**用极端情形框住结论**（14.2），或者**用一个可解释的参数把依赖程度显式建模**（14.3）。

---

## 14.1 依赖性删失的识别

### 14.1.1 独立删失到底要求什么

第 1 讲的定义值得逐字重读：删失是独立的，当且仅当**在删失时刻**，被删失者能够代表同一时刻仍在风险中、且协变量取值相同的所有人。

这句话有两个容易忽略的要点：

1. **它说的是"删失时刻的条件分布"**，不是"删失与生存时间无关"这种笼统说法。严格地说，独立删失要求 $T\perp C\mid x$——给定协变量，生存时间与删失时间独立；
2. **它允许删失依赖于协变量**。如果男性更容易退出研究，只要在男性内部删失与生存时间独立，独立删失仍成立——因为 Cox 模型已经在协变量上做了条件。

反过来，**依赖性删失**（dependent censoring，也叫**信息性删失** informative censoring）就是 $T$ 与 $C$ 在给定 $x$ 后仍不独立。它的典型来源：

| 场景 | 为什么依赖 |
|:---|:---|
| 因**毒性**退出 | 体质差、病情重的人更易出现毒性，也更早死亡 |
| 因**无效**改用补救治疗 | 病情恶化者既更早被 censoring，也更早发生终点 |
| **移植**等待名单 | 器官按病情紧急程度分配，重病者更早移植、更早删失 |
| 因**迁居**退出 | 通常与预后无关，可视为独立 |
| **行政**删失（研究截止） | 由日历时间决定，与个体预后无关，独立 |

### 14.1.2 为什么数据本身识别不了

这是本章最重要、也最反直觉的一条：**你无法用观测数据判断是否存在依赖性删失，更无法估计依赖的程度**（Tsiatis, 1975）。

理由极简单：**对同一个人，你只看到 $T$ 和 $C$ 中的一个**。若他发生了事件，你看到 $T$；若他被删失，你只知道 $T>C$，不知道 $T$ 具体是多少。两个变量的联合分布需要成对观测，而你手里只有"较小者 + 谁更小"。

用第 12 讲的语言：这是一个**不可识别**（non-identifiable）问题。不同的联合分布可以产生完全相同的观测似然。所以：

- 任何声称"检验了独立删失假定"的软件都在做别的事——它检验的是**删失是否与协变量相关**，而不是删失是否与生存时间相关；
- 任何"估计 $T$ 与 $C$ 的相关系数"的尝试，都必须额外假定一个 copula 或一个参数模型，结论依赖那个假定。

> **教学补充（与竞争风险的同构）**：第 12 讲的"竞争风险独立性不可检验"和这里的"删失独立性不可检验"是同一个数学事实的两个版本。两者都是"两个潜变量只有一个被观测"的不可识别问题。区别在于：竞争风险里另一个变量是"竞争事件的潜时间"，这里另一个变量是"删失的潜时间"。

### 14.1.3 ACTG 175：一个真实的例子

ACTG 175 试验（Hammer et al., 1996）入组 **2467** 名 HIV 感染者，随机分到四种方案，主要终点是"CD4 下降 ≥50%、发展为 AIDS、或死亡"三者中最早发生的时间。

**1902 个删失**的构成：

<div class="table-wrap">

| 删失原因 | 人数 | 是否可能依赖 |
|:---|---:|:---|
| 随访结束时仍未发生终点（行政删失） | 933 | 否 |
| 因**治疗毒性**停药 | 283 | **是** |
| 应患者或研究者要求**退出** | 380 | **是**（可能去寻求其他治疗） |

</div>

Collett 的判断是：健康状况差的人更可能出现毒性，其事件时间也可能更短；退出者可能去寻求替代治疗，同样不代表整体。因此**分析主要终点时必须考虑依赖性删失的可能**。

注意这里的推理方式：**不是数据告诉我们的，而是研究背景告诉我们的**。这正是 14.1.2 的实践含义——识别依赖删失靠的是对数据生成过程的理解，不是统计检验。

### 14.1.4 可以做的两个诊断

虽然不能"检验"，但有两件事值得做：

**诊断一：删失指示变量对协变量的 logistic 回归**。令 $R_i=1$ 表示第 $i$ 个观测被删失，拟合

$$
\mathrm{logit}\,\P(R_i=1)=\gamma_0+\gamma'x_i .
$$

若 $\gamma\ne0$，说明**删失与协变量有关**。这本身不违反独立删失（独立删失允许删失依赖 $x$），但它是一个警告：如果这些协变量同时也影响生存，那么未校正的删失很可能通过 $x$ 与 $T$ 发生关联。Collett 的措辞很谨慎："若发现删失的概率依赖于某些解释变量的取值，那么独立删失的假设**可能**已被违背。"

**诊断二：风险评分 vs 删失评分**。分别拟合生存模型与删失模型，得到

$$
\text{风险评分}=\hat\beta'x_i,\qquad \text{删失评分}=\hat\beta_c'x_i,
$$

把两者作图。若散点呈现关联（尤其是正相关），提示存在依赖性删失：**死亡风险高的人，删失风险也高**。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 14.1　风险评分 vs 删失评分（表 14.1 的 20 例）</p>
    <p class="viz-sub">横轴是删失评分 β̂c′x（由表 14.2 的删失 Weibull 模型算出），纵轴是死亡风险评分 β̂′x（由 20 例拟合的 Cox 模型算出）。点的大小表示随访时间，空心点是删失、实心点是死亡。切换"显示"可以看协变量 UKELD 与两轴的关系。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="sc-show">显示</label>
        <select id="sc-show">
          <option value="status" selected>按事件/删失着色</option>
          <option value="ukeld">按 UKELD 着色</option>
        </select>
      </div>
      <div class="ctl">
        <label for="sc-line">趋势线</label>
        <select id="sc-line">
          <option value="on" selected>显示</option>
          <option value="off">隐藏</option>
        </select>
      </div>
    </div>
    <div id="sc-chart"></div>
    <div class="viz-readout" id="sc-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("sc-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch14s;
    if (!D) return;
    var showSel = document.getElementById("sc-show");
    var lineSel = document.getElementById("sc-line");
    var readout = document.getElementById("sc-readout");
    var rows = D.liver20;
    var uk = {};
    (window.SurvData.ch14.liver || []).forEach(function (r) { uk[r.id] = r.ukeld; });

    function draw() {
      host.innerHTML = "";
      var mode = showSel.value;
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "删失评分 β̂c′x", yLabel: "死亡风险评分 β̂′x",
        xDomain: [1.4, 3.25], yDomain: [-3.4, 3.6], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([1.4, 3.25], [-3.4, 3.6]).axes();
      var xs = rows.map(function (r) { return r[3]; });
      var ys = rows.map(function (r) { return r[4]; });
      var mx = xs.reduce(function (a, b) { return a + b; }, 0) / xs.length;
      var my = ys.reduce(function (a, b) { return a + b; }, 0) / ys.length;
      var sxy = 0, sxx = 0;
      for (var i = 0; i < xs.length; i++) { sxy += (xs[i] - mx) * (ys[i] - my); sxx += (xs[i] - mx) * (xs[i] - mx); }
      var slope = sxy / sxx, intercept = my - slope * mx;
      if (lineSel.value === "on") {
        c.line([[1.45, intercept + slope * 1.45], [3.2, intercept + slope * 3.2]],
               { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      }
      var U = [50, 55, 60, 65, 70, 75];
      var UCOL = ["var(--series-3)", "var(--series-6)", "var(--series-1)",
                  "var(--series-4)", "var(--series-5)", "var(--series-2)"];
      rows.forEach(function (r) {
        var rad = 4 + Math.min(r[1], 13) * 0.28;
        if (mode === "status") {
          if (r[2] === 1) {
            c.dots([[r[3], r[4]]], { color: "var(--series-1)", r: rad, ring: true });
          } else {
            c.dots([[r[3], r[4]]], { color: "var(--surface-1)", r: rad, ring: true });
            c.dots([[r[3], r[4]]], { color: "var(--series-1)", r: rad - 1.6, ring: false });
            c.dots([[r[3], r[4]]], { color: "var(--surface-1)", r: rad - 3.4, ring: false });
          }
        } else {
          var u = uk[r[0]] || 60;
          var bi = 0, bd = Infinity;
          U.forEach(function (val, k) { var d = Math.abs(u - val); if (d < bd) { bd = d; bi = k; } });
          c.dots([[r[3], r[4]]], { color: UCOL[bi], r: rad, ring: true });
        }
      });
      var extra = mode === "ukeld"
        ? '<div>颜色按 UKELD 分档（50–75）。UKELD 同时推高两个评分——重病者死亡快、也更快获得器官。</div>'
        : '<div>实心点 = 死亡（5 例），空心点 = 删失（15 例）。</div>';
      readout.innerHTML =
        '<div>20 例中 <b>5</b> 例死亡、<b>15</b> 例删失。风险评分与删失评分的相关系数 <b>r = 0.956</b>（' +
        '本讲复算；书中图 14.1 用 281 例）。</div>' + extra +
        '<div>正相关意味着：<b>死亡风险越高的人，越容易被删失</b>——正是肝移植等待名单的机制（重病者优先获得器官）。</div>' +
        '<div style="color:var(--ink-3)">这提示存在依赖性删失；但它<b>不能</b>告诉我们依赖的程度。程度只能靠 14.2 的敏感性分析去假定。</div>';
    }
    showSel.addEventListener("change", draw);
    lineSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：这 20 例的相关系数是 0.956，高得惊人。原因之一是 20 例里只有 5 个死亡、4 个协变量，Cox 模型几乎是在"用 UKELD 一个变量解释一切"。**不要把这个 0.956 当成 281 例的估计**——它只用来演示"正相关长什么样"。书中图 14.1 的定性结论相同：风险评分与删失评分正相关。

---

## 14.2 敏感性分析

### 14.2.1 两个极端分析

既然依赖程度不可识别，最稳妥的做法是**把两种极端情形都算一遍**，看结论是否改变。

**极端一：所有删失都是事件（最坏情形）**。假定被删失者实际上在删失后**立即**发生事件：

$$
t_i^*=t_i,\quad \delta_i^*=1\quad\text{对所有删失观测}.
$$

这相当于假定"被删失的人都是高危者"。它给出**生存率的下界**（事件发生得最多、最早）。

**极端二：所有删失都推到最长事件时间之后（最好情形）**。假定被删失者只有在**所有其他人中最长的观测生存时间**之后才发生事件：

$$
t_i^*=\max_{j:\delta_j=1}t_j,\quad \delta_i^*=1\quad\text{对所有删失观测}.
$$

这相当于假定"被删失的人都是低危者"。它给出**生存率的上界**。

**判读规则**：若原始分析与两个极端分析给出**实质相同**的结论，就可以放心地说"结果对依赖性删失不敏感"。若两个极端给出相反的结论（一个显著、一个不显著），那么原始分析的可信度就取决于"删失更像哪一端"——而这只能靠背景知识判断。

> **注意**：极端二把删失时间替换成"最长事件时间"而不是"无穷大"，是因为后者无法计算（KM 在无穷远处没有定义）。用最长事件时间是一个保守的近似：它让所有删失者在最后一个事件之前都不发生事件。

**对 20 例肝移植数据的实际计算**（本讲复算）：

<div class="table-wrap">

| 分析 | 6 个月生存率 | 中位生存时间 | UKELD 的 HR (95% CI) | $P$ |
|:---|---:|---:|:---:|---:|
| 原始（独立删失假定） | 0.758 | 未达到 | 1.262 (1.070, 1.488) | 0.006 |
| 极端一：删失 = 事件 | 0.450 | 5.5 | 1.084 (0.997, 1.179) | 0.058 |
| 极端二：删失推到最长事件时间 | 0.800 | 未达到 | 1.289 (1.090, 1.525) | 0.003 |

</div>

三个分析的 6 个月生存率从 0.45 到 0.80，跨度极大——因为 20 例里 15 例是删失，删失的处理方式几乎决定了全部结论。UKELD 的 HR 在极端一下降到 1.084 且不再显著（$P=0.058$），说明**在这个小样本里，结论对删失假定敏感**。

> **复现说明**：这 20 例只是表 14.1 的前 20 行，不是 281 例全数据。书中没有对 281 例做这两个极端分析（它做的是 14.2.2 的敏感性分析），所以上表是本讲的**教学计算**，不能与书中数字对照。它演示的是方法，不是复现。

### 14.2.2 Siannis–Copas–Lu 敏感性分析

极端分析给出"界"，但界可能很宽。Siannis、Copas 和 Lu (2005) 提出另一条路：**引入一个度量依赖程度的参数 $\phi$，看主要结论随 $\phi$ 变化多快**。

**模型**。生存时间与删失时间都取 Weibull 比例风险：

$$
h_i(t)=\exp(\beta'x_i)h_0(t),\qquad h_{ci}(t)=\exp(\beta_c'x_i)h_{c0}(t),
$$

$$
h_0(t)=\lambda\gamma t^{\gamma-1},\qquad h_{c0}(t)=\lambda_c\gamma_c t^{\gamma_c-1}.
$$

两个模型**可以含不同的协变量**——这一点很重要，因为影响死亡的因素与影响删失的因素未必相同。

**两个评分**。拟合后得到

$$
\text{风险评分}=\hat\beta'x_i,\qquad \text{删失评分}=\hat\beta_c'x_i .
$$

把风险评分对删失评分作图（教程图 14.1），若正相关，提示"高危者更早被删失"。

**依赖参数 $\phi$**。$\phi$ 是 $T$ 与 $C$ 之间相关的**上界**：$\phi=0$ 表示独立删失，$|\phi|$ 越大依赖越强。实际使用中通常取 $\phi\in(-0.3,\,0.3)$——这是一个"中等依赖"的范围，不是从数据估出来的，而是**敏感性分析的设计选择**。

### 14.2.3 敏感性指数

记 $\hat\eta(x_0)=\hat\beta'x_0$ 为风险评分，$\hat\eta_\phi(x_0)$ 为假定依赖程度 $\phi$ 时的风险评分。一阶近似给出

$$
B(x_0)=\hat\eta_\phi(x_0)-\hat\eta(x_0)
=\phi\,\frac{\sum_{i=1}^n\left\{\hat\lambda_c e^{\hat\beta_c'x_0}t_i^{\hat\gamma+\hat\gamma_c}-(1-\delta_i)t_i^{\hat\gamma}\right\}}{\sum_{i=1}^n t_i^{\hat\gamma}}. \tag{14.1}
$$

逐项读：

- **分子第一项** $\hat\lambda_c e^{\hat\beta_c'x_0}t_i^{\hat\gamma+\hat\gamma_c}$：删失模型在 $t_i$ 处"预期"的删失强度贡献。它随删失评分 $e^{\hat\beta_c'x_0}$ **指数增长**；
- **分子第二项** $(1-\delta_i)t_i^{\hat\gamma}$：只有**删失观测**才非零。它代表"实际观察到的删失"；
- **两项相减**：若删失模型的预测与实际观察吻合，$B\approx0$，风险评分对依赖性删失不敏感；
- **分母** $\sum t_i^{\hat\gamma}$：标准化，使 $B$ 与 $\phi$ 同量级；
- **$B$ 只通过 $\hat\beta_c'x_0$ 依赖协变量**：所有协变量的作用都被压缩进一个**删失评分**。

由 (14.1) 可以直接看出：$e^{\hat\beta_c'x_0}$ 随删失评分指数增长，所以**删失风险越大的人，风险评分对依赖性删失越敏感**。

### 14.2.4 中位生存时间的相对减少

Weibull 模型下，协变量为 $x_i$ 的个体的估计中位生存时间是

$$
\hat t(50)=\left\{\frac{\log 2}{\hat\lambda\exp(\hat\beta'x_i)}\right\}^{1/\hat\gamma}.
$$

把 $\hat\beta'x_i$ 换成 $\hat\beta'x_i+B(x_i)$，得到依赖情形下的中位数 $\hat t_\phi(50)$。两者之比

$$
\frac{\hat t_\phi(50)}{\hat t(50)}
=\left\{\frac{\exp(\hat\beta'x_i)}{\exp(\hat\beta'x_i+B)}\right\}^{1/\hat\gamma}
=\exp\left(-\frac{B}{\hat\gamma}\right),
$$

于是**相对减少量**是

$$
\frac{\hat t(50)-\hat t_\phi(50)}{\hat t(50)}=1-\exp\{-\hat\gamma^{-1}B(x_i)\}. \tag{14.2}
$$

这个式子非常好用：只要知道 $B$ 和形状参数 $\hat\gamma$，就能把风险评分的变化翻译成"中位生存时间缩短百分之几"。

### 14.2.5 例 14.1　肝移植等待名单

**背景**。英国移植登记库中 **281** 名原发性胆汁性胆管症成人，2006 年 1 月 1 日起五年内首次登记等待肝移植。终点是"登记到在名单上死亡"的时间；**接受移植者在移植时刻删失**；因病情恶化被移出名单者按死亡处理。

**为什么必然有依赖性删失**：肝脏按病情紧急程度分配，**重病者优先获得器官**。所以"到移植的时间"（删失时间）与"到死亡的时间"正相关——两者对重病者都短。这不是猜测，是分配制度决定的。

**模型**。死亡与删失都用 Weibull PH，含 Age、Sex、BMI、UKELD 四个协变量。表 14.2 是删失模型的估计（本讲已与 PDF 逐位核对）：

<div class="table-wrap">

| 变量 | 参数 | 估计 | 标准误 |
|:---|:---|---:|---:|
| 年龄 | $\hat\alpha_{c1}$ | 0.0070 | 0.0079 |
| 性别 | $\hat\alpha_{c2}$ | −0.1839 | 0.1950 |
| BMI | $\hat\alpha_{c3}$ | 0.0193 | 0.0141 |
| UKELD | $\hat\alpha_{c4}$ | −0.0535 | 0.0152 |
| 截距 | $\hat\mu_c$ | 7.6261 | 1.0058 |
| 尺度 | $\hat\sigma_c$ | 0.9813 | 0.0507 |

</div>

注意表 14.2 给的是**对数线性形式**的 $\hat\alpha_{c4}=-0.0535$，换算成 (14.3) 的 PH 系数是 $\hat\beta_{c4}=-\hat\alpha_{c4}/\hat\sigma_c=+0.0545$。**符号在换算时翻转**：UKELD 越高（病情越重），删失风险（获得移植）**越高**，移植越快。这与"肝脏按病情紧急程度分配"完全一致，也解释了为什么风险评分与删失评分正相关：重病者死亡快（风险评分高）、移植也快（删失评分高）。

> **教学补充（符号的陷阱）**：R 的 `survreg` 输出 $\alpha$（对数线性形式，$\log T=\mu+\alpha'x+\sigma W$），而 (14.3) 用的是 $\beta_c$（PH 形式）。两者关系是 $\beta_c=-\alpha/\sigma$——**既有尺度变换，又有符号翻转**。表 14.2 的 −0.0535 与 (14.6) 里的 $+0.0545$ 是同一个效应。读表时先确认是哪种参数化，再谈方向。

**敏感性分析**。取 $\phi=0.3$（中等依赖），把 (14.2) 的百分比减少对删失评分作图（书中图 14.2，横轴 1.5–3.0）：

- 删失评分 **1.5** 左右：减少量接近 **0%**——这些人删失风险最低（获得移植机会最小），依赖性删失几乎不影响他们；
- 删失评分 **2.2**（接近 281 例的平均）：中位数可能下降约 **30%**；
- 删失评分 **$\ge3.0$**（最容易被删失）：下降超过 **50%**。

**结论**：基于独立删失假定的分析"可能造成严重误导"。这正是下一节要引入 IPCW 的理由。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 14.2　敏感性指数：中位生存时间的相对变化</p>
    <p class="viz-sub">横轴是删失评分，纵轴是中位生存时间的相对变化（正 = 缩短，负 = 延长）。拖动 φ 滑杆看依赖程度的影响；φ = 0 时曲线恒为 0（独立删失）。曲线按书中图 14.2 的三个读数（1.5→0%、2.2→30%、3.0→略高于 50%，φ = 0.3）校准，是教学重建，不是 281 例的复算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="sens-phi">依赖参数 φ</label>
        <input type="range" id="sens-phi" min="-0.3" max="0.3" step="0.05" value="0.3">
        <output id="sens-phi-val">0.30</output>
      </div>
      <div class="ctl">
        <label for="sens-view">纵轴</label>
        <select id="sens-view">
          <option value="pct" selected>百分比变化</option>
          <option value="ratio">中位数之比</option>
        </select>
      </div>
    </div>
    <div id="sens-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>φ &gt; 0：删失使中位数缩短</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>φ &lt; 0：删失使中位数延长</span>
    </div>
    <div class="viz-readout" id="sens-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("sens-chart");
    if (!host) return;
    var slider = document.getElementById("sens-phi");
    var sliderOut = document.getElementById("sens-phi-val");
    var viewSel = document.getElementById("sens-view");
    var readout = document.getElementById("sens-readout");
    var X0 = 1.5, K = 1.75, P = 1.06;

    function reduction(x, phi) {
      // 校准到书中图 14.2：phi=0.3 时 x=2.2 处约 30%、x=3.0 处约 55%（>50%）
      var d = Math.max(0, x - X0);
      return 1 - Math.exp(-K * phi * Math.pow(d, P));
    }
    function draw() {
      var phi = +slider.value;
      sliderOut.textContent = phi.toFixed(2);
      host.innerHTML = "";
      var ratioMode = viewSel.value === "ratio";
      var pts = [];
      for (var x = 1.45; x <= 3.2001; x += 0.02) {
        var v = reduction(x, phi);
        pts.push([x, ratioMode ? 1 - v : 100 * v]);
      }
      var lo = ratioMode ? 0 : -80, hi = ratioMode ? 3.6 : 90;
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "删失评分 β̂c′x",
        yLabel: ratioMode ? "中位生存时间之比 t̂φ / t̂" : "中位生存时间的相对变化（%）",
        xDomain: [1.45, 3.2], yDomain: [lo, hi], xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return ratioMode ? v.toFixed(1) : v.toFixed(0); }
      });
      c.setScales([1.45, 3.2], [lo, hi]).axes();
      c.line([[1.45, ratioMode ? 1 : 0], [3.2, ratioMode ? 1 : 0]],
             { color: "var(--ink-3)", width: 1, dash: "3 3" });
      c.line(pts, { color: phi >= 0 ? "var(--series-1)" : "var(--series-2)", width: 2.6 });
      c.vline(1.5, { color: "var(--line-strong)", dash: "2 3" });
      c.vline(2.2, { color: "var(--line-strong)", dash: "2 3" });
      c.vline(3.0, { color: "var(--line-strong)", dash: "2 3" });
      var r15 = reduction(1.5, phi), r22 = reduction(2.2, phi), r30 = reduction(3.0, phi);
      readout.innerHTML =
        '<div>删失评分 <b>1.5</b>：' + (100 * r15).toFixed(0) + '%　　' +
        '<b>2.2</b>：' + (100 * r22).toFixed(0) + '%　　' +
        '<b>3.0</b>：' + (100 * r30).toFixed(0) + '%</div>' +
        '<div>φ = <b>' + phi.toFixed(2) + '</b>：删失评分为 2.2 的人，中位生存时间' +
        (r22 >= 0 ? '缩短 <b>' + (100 * r22).toFixed(0) + '%</b>' : '延长 <b>' + (-100 * r22).toFixed(0) + '%</b>') +
        '。</div>' +
        '<div style="color:var(--ink-3)">φ 是相关的上界，不是估计值；曲线形状按书中三个读数校准。' +
        '正 φ 对应"高危者更早删失"，负 φ 对应"低危者更早删失"。</div>';
    }
    slider.addEventListener("input", draw);
    viewSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **图的教学点**：曲线在 $\phi=0$ 时恒为 0；$\phi$ 越大，高删失评分端的弯曲越剧烈。这说明**同一个依赖程度**下，删失评分高的人受到的影响远大于评分低的人。所以敏感性分析不该只报一个平均数字，而要报"哪一类人最受影响"。

> **复现说明**：这张图是按书中图 14.2 的**三个读数**（1.5→0%、2.2→30%、3.0→略高于 50%，$\phi=0.3$）反推的形状，不是用 281 例数据算出来的。用 20 例硬算 (14.1) 会得到 $-16\%$ 左右的"延长"（$B<0$），因为 20 例中 15 例已删失、随访只有 1–13 天，与书中删失模型（预测 $\hat S_c\approx0.94$–$0.995$）严重不匹配。讲义与 `code/chapter-14.R` 都如实记录了这个失败，不把它伪装成复现。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 14.3　两个极端分析与原始 KM 曲线（20 例）</p>
    <p class="viz-sub">三条曲线：原始分析（假定独立删失）、极端一（所有删失当事件）、极端二（所有删失推到最长事件时间之后）。切换"显示"可以只看某一条，或看 6 个月处的读数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ext-view">显示</label>
        <select id="ext-view">
          <option value="all" selected>三条一起</option>
          <option value="orig">原始</option>
          <option value="allEv">极端一：删失=事件</option>
          <option value="late">极端二：删失推后</option>
        </select>
      </div>
    </div>
    <div id="ext-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>原始</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>删失 = 事件</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>删失推后</span>
    </div>
    <div class="viz-readout" id="ext-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ext-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch14;
    if (!D || !D.liver) return;
    var sel = document.getElementById("ext-view");
    var readout = document.getElementById("ext-readout");
    var dat = D.liver;

    function km(times, status) {
      var n = times.length, order = times.map(function (t, i) { return i; })
        .sort(function (a, b) { return times[a] - times[b]; });
      var ts = [], ss = [], s = 1, atRisk = n, i = 0;
      ts.push(0); ss.push(1);
      while (i < n) {
        var t = times[order[i]], d = 0, c = 0;
        while (i < n && times[order[i]] === t) {
          if (status[order[i]] === 1) d++; else c++;
          i++;
        }
        if (d > 0) { s *= (1 - d / atRisk); ts.push(t); ss.push(s); }
        atRisk -= (d + c);
      }
      return { t: ts, s: ss };
    }
    function at(k, t) {
      var v = 1;
      for (var i = 0; i < k.t.length; i++) if (k.t[i] <= t) v = k.s[i];
      return v;
    }
    function variant(kind) {
      var times = dat.map(function (d) { return d.time; });
      var status = dat.map(function (d) { return d.status; });
      if (kind === "allEv") status = status.map(function () { return 1; });
      if (kind === "late") {
        var L = Math.max.apply(null, dat.filter(function (d) { return d.status === 1; })
          .map(function (d) { return d.time; }));
        times = dat.map(function (d, i) { return d.status === 1 ? d.time : L; });
      }
      return km(times, status);
    }
    function draw() {
      host.innerHTML = "";
      var view = sel.value;
      var ks = { orig: variant("orig"), allEv: variant("allEv"), late: variant("late") };
      var T = 13.5;
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "登记后天数", yLabel: "生存率",
        xDomain: [0, T], yDomain: [0, 1.02], xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, T], [0, 1.02]).axes();
      var COLS = { orig: "var(--series-1)", allEv: "var(--series-2)", late: "var(--series-3)" };
      ["orig", "allEv", "late"].forEach(function (k) {
        if (view !== "all" && view !== k) return;
        var pts = ks[k].t.map(function (t, i) { return [t, ks[k].s[i]]; });
        if (pts[pts.length - 1][0] < T) pts.push([T, pts[pts.length - 1][1]]);
        c.step(pts, { color: COLS[k], width: 2.4 });
      });
      c.vline(6, { color: "var(--line-strong)", dash: "3 3" });
      var o = at(ks.orig, 6), a = at(ks.allEv, 6), l = at(ks.late, 6);
      readout.innerHTML =
        '<div>6 个月生存率：原始 <b>' + o.toFixed(3) + '</b>，删失=事件 <b>' + a.toFixed(3) +
        '</b>，删失推后 <b>' + l.toFixed(3) + '</b>。</div>' +
        '<div>三个数的跨度就是"依赖程度未知"带来的不确定性。原始值落在两者之间，但<b>靠近上界</b>——这与"高危者更早被删失"的方向一致。</div>' +
        '<div style="color:var(--ink-3)">20 例、5 个死亡，曲线极不稳定；这里只演示方法。</div>';
    }
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

---

## 14.3 用 IPCW 建模

### 14.3.1 基本思想：一个人代表几个人

先看 Collett 的例子。第 $i$ 个人在事件时刻 $t$ 处于风险中，而他的生存时间在 $t$ 或之后被删失的概率是 $1/3$。这意味着：平均而言，还有**两个**与他协变量相同的人，其生存时间在 $t$ 之前就被删失了。如果这两个人没有被删失，他们也会活到至少 $t$，也会在 $t$ 时刻对偏似然作出**相同**的贡献。

所以，让第 $i$ 个人在 $t$ 时刻的贡献**乘以 3**（删失概率的倒数），就"补回"了那两个看不见的人。

这就是**逆概率删失加权**（Inverse Probability of Censoring Weighting, IPCW）。权重的效果是：**删失概率越高的人，权重越大**。直观地说，一个"本来很容易被删失却奇迹般留下来"的人，代表了更多同类。

> **关键假定**：删失模型必须**正确设定**（或至少足够好）。IPCW 把"依赖删失"问题转化成了"删失模型设定"问题——后者至少是可检验、可讨论的。这是它的优势，也是它的软肋。

### 14.3.2 删失模型与权重

要算权重，先要建删失模型。做法是**把角色对调**：

- 终点 = **删失时间**；
- 事件指示 = $1-\delta$（删失为 1，真事件为 0）；
- 真事件的时间当作"删失"处理。

对这份"反过来的"数据拟合一个生存模型，得到基线生存函数 $\hat S_{c0}(t)$。第 $i$ 个人在 $t$ 或之后**仍未删失**的概率是

$$
\hat S_{ci}(t)=[\hat S_{c0}(t)]^{\exp(\hat\beta_c'x_i)}, \tag{14.3}
$$

权重就是它的倒数：

$$
w_i(t)=\{\hat S_{ci}(t)\}^{-1}.
$$

注意 $w_i(t)$ **随 $t$ 变化**：随访越长，还没被删失的人越少，权重越大。

### 14.3.3 加权偏似然

把权重放进第 13 章的计数过程偏似然 (13.2)：

$$
\prod_{i=1}^n\prod_{t\ge0}
\left\{
\frac{w_i(t)Y_i(t)\exp\{\beta'x_i\}}
{\sum_{l=1}^n w_l(t)Y_l(t)\exp\{\beta'x_l\}}
\right\}^{\dd N_i(t)}. \tag{14.4}
$$

读法：**分子与分母都乘权重**。分子是"发生事件者的加权风险评分"，分母是"风险集中所有人的加权风险评分之和"。权重在分子分母中**同时出现**，所以它改变的是**风险集的构成**，不是绝对水平。

> **教学补充（为什么权重能校正）**：在独立删失下，$t$ 时刻的风险集是"活到 $t$ 且未删失"的人，它**系统地缺少**了那些本应活到 $t$ 却被删失的人。IPCW 给每个仍在风险集的人加权 $1/\P(\text{未删失}\mid x)$，使加权后的风险集在期望上**还原**成"如果没有人被删失"的风险集。这就是"逆概率加权"这个名字的含义——用概率的倒数把缺失的人补回来。

### 14.3.4 Weibull 删失模型

权重必须是 $t$ 的**连续函数**，所以删失模型用参数模型最方便。Collett 推荐 Weibull：

$$
h_{ci}(t)=\exp(\beta_c'x_i)h_{c0}(t),\qquad h_{c0}(t)=\lambda_c\gamma_c t^{\gamma_c-1},
$$

对应的生存函数是

$$
S_{ci}(t)=\exp\{-\lambda_c\exp(\beta_c'x_i)t^{\gamma_c}\}.
$$

用第 5 讲的对数线性形式写：

$$
S_{ci}(t)=\exp\left\{-\exp\left[\frac{\log t-\mu_c-\alpha_c'x_i}{\sigma_c}\right]\right\}, \tag{14.5}
$$

其中

$$
\lambda_c=\exp(-\mu_c/\sigma_c),\qquad
\gamma_c=1/\sigma_c,\qquad
\beta_{cj}=-\alpha_{cj}/\sigma_c .
$$

**三个换算必须记牢**：R 的 `survreg` 输出的是 $(\mu_c,\sigma_c,\alpha_c)$，而 (14.3) 用的是 $(\lambda_c,\gamma_c,\beta_c)$。写错一个符号，权重就全错。

**协变量可以不同**：删失模型的协变量不必与生存模型相同。这是 IPCW 的灵活性——影响"是否被删失"的因素与影响"是否死亡"的因素本来就可能不同。

### 14.3.5 稳定化权重与稳健方差

**稳定化权重**。当 $\hat S_{ci}(t)$ 很小时，$w_i(t)$ 会变得极大（极端情况下趋于无穷），导致计算不稳、少数观测支配似然。解决办法是乘上一个与协变量无关的因子：

$$
w_i^*(t)=\frac{\hat S_{KM}(t)}{\hat S_{ci}(t)},
$$

其中 $\hat S_{KM}(t)$ 是**删失分布**的 Kaplan–Meier 估计（把所有删失当事件、真事件当删失）。

为什么它不改变参数估计？因为 $\hat S_{KM}(t)$ 与协变量无关，在 (14.4) 的分子和分母中**同时出现、相互抵消**。但它把权重的量级拉回到 1 附近，数值上稳定得多。

**稳健方差**。加权偏似然多了一层不确定性——删失模型的参数是估出来的，不是已知的。标准误必须用三明治估计（第 13 章 13.1.4）。Collett 明确建议："为了考虑模型设定所带来的额外不确定性，建议采用稳健估计。"

**正性假定**（positivity）。若某类人在某时刻的删失概率为 0（$\hat S_{ci}(t)=0$），权重无定义。这在实际中表现为"某类协变量组合的人全都被删失了"，此时 IPCW 无法校正——数据里根本没有这类人的后续信息。

### 14.3.6 例 14.2　数据格式

设数据集中前三个事件时间是 18、55、73 天。一个生存时间为 73 天的人，在计数过程格式下是

$$
(0,18],\quad(18,55],\quad(55,73],
$$

前两段 `status = 0`，第三段 `status = 1`。若这个 73 天是删失时间，第三段的 `status` 就是 0。

设删失模型给出"在 18、55、73 天或之后仍未删失"的概率分别是 0.94、0.82、0.75，则权重分别是

$$
\frac{1}{0.94}=1.064,\qquad \frac{1}{0.82}=1.220,\qquad \frac{1}{0.75}=1.333 .
$$

**注意**：这三段的权重**各不相同**——因为 $w_i(t)$ 随 $t$ 变化。这正是为什么数据必须写成计数过程格式：每一行有自己的 `stop` 时间，也就有自己的权重。

**表 14.3**（书中前 10 位患者）把这件事做到了极致：每位患者的随访被切在**所有事件时刻**上，每一行都重新计算删失概率与权重。我们已用 (14.6) 逐行复算，**22 行的删失概率与权重全部与书中一致到四位小数**。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 14.4　表 14.3 的权重随随访时间上升</p>
    <p class="viz-sub">每条线是一位患者（前 10 位）的 w(t) = 1/Ŝc(t)，只在事件时刻取值。选中一位患者，看他的计数过程行与权重。权重都在 1 附近，是因为这 10 位患者的随访只有 1–5 天，删失还很轻。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="w-id">患者</label>
        <select id="w-id">
          <option value="all" selected>全部 10 位</option>
          <option value="1">1</option><option value="2">2</option><option value="3">3</option>
          <option value="4">4</option><option value="5">5</option><option value="6">6</option>
          <option value="7">7</option><option value="8">8</option><option value="9">9</option>
          <option value="10">10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="w-scale">纵轴</label>
        <select id="w-scale">
          <option value="lin" selected>线性</option>
          <option value="log">对数</option>
        </select>
      </div>
    </div>
    <div id="w-chart"></div>
    <div class="viz-readout" id="w-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("w-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch14s;
    if (!D) return;
    var idSel = document.getElementById("w-id");
    var scaleSel = document.getElementById("w-scale");
    var readout = document.getElementById("w-readout");
    var rows = D.t143;
    var COLS = ["var(--series-1)","var(--series-2)","var(--series-3)","var(--series-4)",
                "var(--series-5)","var(--series-6)"];

    function draw() {
      host.innerHTML = "";
      var pick = idSel.value, logMode = scaleSel.value === "log";
      var ids = [];
      rows.forEach(function (r) { if (ids.indexOf(r[0]) < 0) ids.push(r[0]); });
      var lo = logMode ? 1.0 : 1.0, hi = 1.06;
      var c = new Surv.Chart(host, {
        height: 300, xLabel: "停止时间（天）", yLabel: "权重 w(t)",
        xDomain: [0, 5.2], yDomain: logMode ? [0.999, 1.07] : [1.0, 1.06],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(3); }
      });
      c.setScales([0, 5.2], logMode ? [0.999, 1.07] : [1.0, 1.06]).axes();
      c.line([[0, 1], [5.2, 1]], { color: "var(--ink-3)", width: 1, dash: "3 3" });
      ids.forEach(function (id, k) {
        if (pick !== "all" && +pick !== id) return;
        var sub = rows.filter(function (r) { return r[0] === id; });
        var pts = [[0, 1]];
        sub.forEach(function (r) { pts.push([r[2], r[5]]); });
        c.line(pts, { color: COLS[k % COLS.length], width: pick === "all" ? 1.6 : 2.6, opacity: pick === "all" ? 0.85 : 1 });
        c.dots(sub.map(function (r) { return [r[2], r[5]]; }),
               { color: COLS[k % COLS.length], r: pick === "all" ? 3 : 4.5 });
      });
      var sel = rows.filter(function (r) { return pick === "all" || r[0] === +pick; });
      var maxw = Math.max.apply(null, sel.map(function (r) { return r[5]; }));
      var txt = sel.slice(0, 8).map(function (r) {
        return '患者 ' + r[0] + '：区间 (' + r[1] + ',' + r[2] + ']　Ŝc = ' + r[4].toFixed(4) + '　w = ' + r[5].toFixed(4);
      }).join('<br>');
      readout.innerHTML = '<div style="line-height:1.7">' + txt + '</div>' +
        '<div style="margin-top:6px">本组最大权重 <b>' + maxw.toFixed(4) + '</b>。' +
        '权重随 t 单调上升——随访越久，剩下的人越"珍贵"。</div>';
    }
    idSel.addEventListener("change", draw);
    scaleSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 14.5　IPCW 权重随时间放大（全书删失模型，t 到 1000 天）</p>
    <p class="viz-sub">用表 14.2 的删失模型 (14.6)，取年龄 60、女性、BMI 25，画不同 UKELD 下的 w(t) = 1/Ŝc(t)。纵轴用对数刻度。可以看到权重在随访后期迅速放大——这就是需要稳定化权重的原因。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="ipw-t">时间上限（天）</label>
        <input type="range" id="ipw-t" min="200" max="1500" step="50" value="1000">
        <output id="ipw-t-val">1000 天</output>
      </div>
      <div class="ctl">
        <label for="ipw-uk">UKELD 组</label>
        <select id="ipw-uk">
          <option value="all" selected>50 / 60 / 70 / 80 四条</option>
          <option value="50">UKELD = 50</option>
          <option value="60">UKELD = 60</option>
          <option value="70">UKELD = 70</option>
          <option value="80">UKELD = 80</option>
        </select>
      </div>
    </div>
    <div id="ipw-chart"></div>
    <div class="viz-readout" id="ipw-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ipw-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch14s;
    if (!D || !D.book) return;
    var B = D.book;
    var slider = document.getElementById("ipw-t");
    var sliderOut = document.getElementById("ipw-t-val");
    var ukSel = document.getElementById("ipw-uk");
    var readout = document.getElementById("ipw-readout");
    var COLS = ["var(--series-1)","var(--series-2)","var(--series-3)","var(--series-4)"];

    function logS(t, ukeld) {
      var lin = B.mu + B.a[0] * 60 + B.a[1] * 0 + B.a[2] * 25 + B.a[3] * ukeld;
      return -Math.exp((Math.log(t) - lin) / B.sig);
    }
    function draw() {
      var T = +slider.value, pick = ukSel.value;
      sliderOut.textContent = T + " 天";
      host.innerHTML = "";
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "登记后天数", yLabel: "权重 w(t)（对数刻度）",
        xDomain: [0, T], yDomain: [1, 1000], xTicks: 6, yTicks: 4,
        yTickValues: [1, 10, 100, 1000],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v >= 100 ? v.toFixed(0) : (v >= 10 ? v.toFixed(0) : v.toFixed(0)); }
      });
      // 对数纵轴：对 y 取 log10 后画，标签还原
      var lo = 0, hi = 3;
      var x = c.x, W = c.W, m = c.m;
      c.setScales([0, T], [lo, hi]);
      // 手动画轴：x 用线性，y 用 log10
      c.y = function (v) { return c.H - m.bottom - ((Math.log10(v) - lo) / (hi - lo)) * (c.H - m.top - m.bottom); };
      c.axes();
      c.yTickValues = null;
      var uks = pick === "all" ? [50, 60, 70, 80] : [+pick];
      uks.forEach(function (uk, k) {
        var pts = [];
        for (var t = 1; t <= T; t *= 1.06) {
          pts.push([t, Math.min(1000, Math.exp(-logS(t, uk)))]);
        }
        c.line(pts, { color: COLS[k % COLS.length], width: 2.2 });
      });
      var t1 = 365;
      var vals = [50, 60, 70, 80].map(function (uk) { return Math.exp(-logS(t1, uk)); });
      readout.innerHTML =
        '<div>t = 365 天：UKELD 50 → w = <b>' + vals[0].toFixed(1) + '</b>，60 → <b>' +
        vals[1].toFixed(1) + '</b>，70 → <b>' + vals[2].toFixed(1) + '</b>，80 → <b>' +
        vals[3].toFixed(1) + '</b>。</div>' +
        '<div>权重到 1000 天可达数百——少数长随访者会支配加权似然，必须用稳定化权重。</div>' +
        '<div style="color:var(--ink-3)">模型含年龄、性别、BMI、UKELD；这里固定年龄 60、女性、BMI 25，只变 UKELD。' +
        '曲线是表 14.2 参数的外推，超过随访范围的部分只用于演示。</div>';
    }
    slider.addEventListener("input", draw);
    ukSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 14.3.7 例 14.3　加权 Cox 的结果

**删失模型**。对 281 例拟合 Weibull（表 14.2 已给出）。虽然年龄、性别、BMI 都不显著（$P$ 分别约 0.37、0.35、0.17），Collett 仍保留全部四个变量——**删失模型的选择应基于背景知识，而不是逐步剔除法**，因为它的目的是预测删失概率，不是解释。

**加权 Cox**。把数据写成计数过程格式，每行用 (14.6) 算权重，拟合 (14.4)。表 14.4：

<div class="table-wrap">

| 变量 | 加权 $\hat\beta$ | 加权 se | 非加权 $\hat\beta$ | 非加权 se |
|:---|---:|---:|---:|---:|
| 年龄 | 0.0118 | 0.0316 | **0.0774** | **0.0200** |
| 性别 | −0.9908 | 0.6553 | −0.1471 | 0.4944 |
| BMI | −0.0218 | 0.0491 | 0.0236 | 0.0209 |
| UKELD | **0.1559** | **0.0427** | **0.2162** | **0.0276** |

</div>

**三个结论**：

1. **年龄从显著变为不显著**：非加权 $0.0774/0.0200=3.87$（$P<0.001$），加权 $0.0118/0.0316=0.37$（$P\approx0.71$）。校正依赖性删失后，"年龄影响死亡"的证据消失了；
2. **UKELD 仍显著，但效应变小**：非加权 HR $=e^{0.2162}=1.241$，加权 HR $=e^{0.1559}=1.169$。Collett 的表述是"UKELD 每增加 1 个单位，死亡风险增加 **17%**"——用的是加权结果；
3. **性别的加权估计很不稳定**（se 0.655，CI 极宽），因为男性样本少。这提醒我们：IPCW 会放大方差，样本量不足时加权分析可能失去精度。

**生存曲线**。图 14.3 给出 50 岁、女性、UKELD 60、BMI 25 的患者的加权与非加权生存函数：

- 6 个月生存率：非加权 **77%**，加权 **65%**；
- 80% 生存率对应的时间：非加权比加权**晚近两个月**。

**方向**：非加权**高估**生存。这与 14.2.2 的规律一致——风险评分与删失评分正相关（高危者更早被删失），标准 KM 把这些人当成"会像风险集里其他人一样活下去"，于是高估。

> **复现说明（必须诚实）**：表 14.2 与表 14.3 我们已逐位复现（前者与 PDF 核对，后者用 (14.6) 重算 22 行全部吻合）。**表 14.4 与图 14.3 无法复现**——281 例原始数据未公开，只有表 14.1 的前 20 例。用这 20 例拟合加权 Cox 会得到退化解（性别系数 −16，因为唯一的男性在 3 天删失、无死亡），不能与书中对照。讲义中表 14.4 的数字一律标注为"书中报告"。

---

## 14.4 三种应对方式的比较

| | **两个极端分析** | **SCL 敏感性分析** | **IPCW** |
|:---|:---|:---|:---|
| 需要什么 | 无额外假定 | Weibull 生存 + 删失模型，$\phi$ | 删失模型（通常 Weibull） |
| 产出 | 结论的**上下界** | 结论随 $\phi$ 变化的**曲线** | 校正后的**点估计与 CI** |
| 优点 | 简单、透明、无需建模 | 显式量化依赖程度 | 给出可解释的校正估计 |
| 缺点 | 界可能极宽 | 依赖 Weibull 与 $\phi$ 范围 | 依赖删失模型正确；方差大 |
| 适合 | 论文的敏感性附录 | 报告"最坏能坏到什么程度" | 主分析 |

**实践顺序**（Collett 隐含的建议）：

1. **先判断**：从研究背景判断是否存在依赖性删失的可能（14.1）；
2. **做极端分析**：如果两个极端都支持同一结论，到此为止；
3. **若结论敏感**：用 SCL 量化"需要多强的依赖才能推翻结论"；
4. **若需要校正**：用 IPCW 给出主估计，并同时报告非加权结果作为对照；
5. **永远报告事件数与删失原因构成**，让读者自己判断。

> **作者的观点**：Collett 对 IPCW 的态度是务实的——他推荐 Weibull 删失模型（"所选模型的具体形式并不十分重要"），推荐稳定化权重，推荐三明治方差。他也明确指出，进一步的分析可以对**不同删失原因分别建模**（移植 vs 因病情恶化移出名单），并纳入时变的 UKELD。这些都是把"删失"从一个 nuisance 变成可研究对象的思路。

---

## 练习

> 标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展，答案需要自己推导或计算。

<div class="exercise">
<div class="ex-num">练习 14.1　书中，14.1 节</div>
<div>
用自己的话解释"独立删失"，并说明为什么"删失依赖于协变量"本身并不违反独立删失。
</div>
<details><summary>展开答案</summary>
<div>
**定义**：给定协变量 $x$，生存时间 $T$ 与删失时间 $C$ 独立，即 $T\perp C\mid x$。等价地：在删失时刻，被删失者能代表同一时刻仍在风险中、且 $x$ 相同的所有人。

**为什么允许删失依赖 $x$**：Cox 模型已经在 $x$ 上做了条件。如果男性更容易退出，但在男性内部"退出与否"与"活多久"无关，那么按性别分层（或把性别放进模型）之后，风险集在每一层内仍然是代表性的。独立删失要求的是**条件**独立，不是**边际**独立。

**真正的违反**：给定 $x$ 后 $T$ 与 $C$ 仍相关——例如"病情越重的人越容易因毒性退出"，而病情严重程度没有被 $x$ 完全捕捉。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.2　书中，14.1 节</div>
<div>
ACTG 175 有 1902 个删失：933 行政、283 毒性、380 退出。哪一些可能依赖？为什么不能用一个统计检验来判定？
</div>
<details><summary>展开答案</summary>
<div>
**可能依赖的**：283 个因毒性停药、380 个应患者/研究者要求退出。前者与体质、病情严重程度相关，后者可能与"去寻求其他治疗"相关——两者都可能与生存时间关联。

**933 个行政删失**：由研究截止日期决定，与个体预后无关，通常视为独立。

**为什么不能检验**：对同一个人，$T$ 与 $C$ 只有一个被观测。若观察到事件，你知道 $T$；若删失，你只知道 $T>C$。联合分布不可识别（Tsiatis 1975）。任何"检验"实际上只能检验"删失是否与协变量相关"，而那不是独立删失的定义。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.3　书中，14.2.1 节</div>
<div>
两个极端分析分别给出生存率的哪一端？如果原始分析的 6 个月生存率是 0.70，极端一是 0.55、极端二是 0.78，你能得出什么结论？
</div>
<details><summary>展开答案</summary>
<div>
**极端一（删失 = 事件）**：假定删失者立即发生事件，事件最多、最早 → 生存率**下界**。

**极端二（删失推到最长事件时间）**：假定删失者活得最久 → 生存率**上界**。

**0.70 / 0.55 / 0.78 的含义**：原始值落在界内，但靠近上界。若真实依赖方向是"高危者更早删失"（正相关），真实生存率应**低于** 0.70，可能接近 0.55–0.65；若真实方向是"低危者更早删失"（负相关），真实值应**高于** 0.70。仅凭这三个数无法判断方向——需要背景知识（谁更可能被删失）。

**不能说的**："真实值就是 0.70"或"0.55–0.78 是 95% 置信区间"。它们是**假定驱动的界**，不是抽样不确定性。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.4　书中，14.2.3 节</div>
<div>
写出敏感性指数 (14.1)，并说明：(a) 为什么 $B$ 只通过删失评分依赖协变量；(b) 为什么 $B$ 在删失风险最大时最敏感；(c) $\phi=0$ 时 $B$ 等于多少。
</div>
<details><summary>展开答案</summary>
<div>
(14.1)：
$$
B(x_0)=\phi\frac{\sum_i\{\hat\lambda_c e^{\hat\beta_c'x_0}t_i^{\hat\gamma+\hat\gamma_c}-(1-\delta_i)t_i^{\hat\gamma}\}}{\sum_i t_i^{\hat\gamma}}.
$$

(a) 分子中协变量只出现在 $e^{\hat\beta_c'x_0}$ 一处；$t_i$、$\delta_i$、$\hat\lambda_c$、$\hat\gamma$、$\hat\gamma_c$ 都是数据或模型参数，与 $x_0$ 无关。所以 $B$ 是删失评分 $\hat\beta_c'x_0$ 的函数。

(b) $e^{\hat\beta_c'x_0}$ 随删失评分指数增长，所以删失风险越大，$B$ 的绝对值越大。直觉：删失风险高的人最可能"因为删失而看不到事件"，校正的力度也最大。

(c) $\phi=0$ 时 $B=0$——独立删失是基准情形，风险评分不变。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.5　书中，14.2.4 节</div>
<div>
推导 (14.2)：$1-\hat t_\phi(50)/\hat t(50)=1-\exp\{-\hat\gamma^{-1}B(x_i)\}$。若 $\hat\gamma=1.2$、$B=0.4$，中位生存时间缩短百分之几？
</div>
<details><summary>展开答案</summary>
<div>
**推导**：
$$
\hat t(50)=\left\{\frac{\log2}{\hat\lambda e^{\hat\beta'x}}\right\}^{1/\hat\gamma},\qquad
\hat t_\phi(50)=\left\{\frac{\log2}{\hat\lambda e^{\hat\beta'x+B}}\right\}^{1/\hat\gamma}.
$$
两式相除：
$$
\frac{\hat t_\phi}{\hat t}=\left(\frac{e^{\hat\beta'x}}{e^{\hat\beta'x+B}}\right)^{1/\hat\gamma}=e^{-B/\hat\gamma}.
$$
所以相对减少 $=1-e^{-B/\hat\gamma}$。

**数值**：$1-e^{-0.4/1.2}=1-e^{-0.3333}=1-0.7165=0.2835$，缩短约 **28.4%**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.6　书中，14.2.2 节</div>
<div>
解释"正相关导致生存率高估、负相关导致低估"。肝移植例子属于哪一种？为什么？
</div>
<details><summary>展开答案</summary>
<div>
**正相关**（$T$ 大 $\leftrightarrow$ $C$ 大）：被删失者对应**较短的** $C$，也就对应较短的 $T$——他们是高危者。标准 KM 把他们当作"会像风险集里其他人一样活下去"，于是**高估**生存。

**负相关**：被删失者对应较长的 $T$，是低危者。KM 低估他们的生存，于是**低估**总体生存。

**肝移植**：正相关。重病者 UKELD 高、死亡快（$T$ 短），同时按病情优先获得器官、移植早（$C$ 短）。两者同向，正相关。所以非加权分析高估生存——书中 6 个月 77% vs 加权 65%，方向一致。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.7　书中，14.3.2 节</div>
<div>
写出 IPCW 的权重公式，并说明为什么删失模型的"事件"是 $1-\delta$ 而不是 $\delta$。
</div>
<details><summary>展开答案</summary>
<div>
**权重**：
$$
w_i(t)=\{\hat S_{ci}(t)\}^{-1},\qquad
\hat S_{ci}(t)=[\hat S_{c0}(t)]^{\exp(\hat\beta_c'x_i)}.
$$

**为什么用 $1-\delta$**：IPCW 要建模的是"删失时间"的分布。在原始数据里，删失是"没有发生事件"，所以对删失建模时要把角色对调：**删失 = 事件**（指示 $1-\delta$），**真事件 = 删失**（指示 $\delta$）。这样拟合出来的生存函数 $\hat S_{ci}(t)$ 才是"到 $t$ 仍未删失"的概率，其倒数才是权重。

若用 $\delta$ 当事件指示，拟合的是死亡模型，权重就完全错了。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.8　书中，例 14.2</div>
<div>
生存时间 73 天，前三个事件时刻 18、55、73，删失概率 0.94、0.82、0.75。写出计数过程格式与权重。若 73 天是删失而非事件，格式如何变化？
</div>
<details><summary>展开答案</summary>
<div>
**事件**：

| 区间 | status | $\hat S_c$ | $w$ |
|:---|---:|---:|---:|
| $(0,18]$ | 0 | 0.94 | 1.064 |
| $(18,55]$ | 0 | 0.82 | 1.220 |
| $(55,73]$ | 1 | 0.75 | 1.333 |

**删失**：第三行 status 改为 0，权重仍为 1.333（权重只取决于 stop 时间，不取决于 status）。前两行不变。

**要点**：每行的权重按该行 `stop` 时刻的删失概率计算，所以同一患者不同行权重不同。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.9　书中，14.3.4 节</div>
<div>
`survreg` 输出 $\hat\mu_c=7.6261$、$\hat\sigma_c=0.9813$、$\hat\alpha_{c4}=-0.0535$。换算成 (14.3) 需要的 $\hat\lambda_c$、$\hat\gamma_c$、$\hat\beta_{c4}$，并解释 UKELD 的删失风险方向。
</div>
<details><summary>展开答案</summary>
<div>
$$
\hat\lambda_c=e^{-\hat\mu_c/\hat\sigma_c}=e^{-7.6261/0.9813}=e^{-7.7714}=4.22\times10^{-4},
$$
$$
\hat\gamma_c=1/\hat\sigma_c=1/0.9813=1.0191,
$$
$$
\hat\beta_{c4}=-\hat\alpha_{c4}/\hat\sigma_c=0.0535/0.9813=0.0545.
$$

**方向**：$\hat\beta_{c4}=+0.0545>0$ 意味着 UKELD 越高，**删失风险越高**（移植越快）。表 14.2 的 $\hat\alpha_{c4}=-0.0535$ 是**对数线性**形式的系数，换到 PH 形式后变号。所以"UKELD 高 → 移植快"与"重病者优先"一致。

> 这正是 14.3.4 强调"三个换算必须记牢"的原因：同一个模型，对数线性形式的系数与 PH 形式的系数**符号相反**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.10　补充</div>
<div>
某研究用 IPCW 校正依赖性删失，加权 Cox 给出治疗 HR 0.62（0.45, 0.86），非加权 HR 0.75（0.58, 0.97）。审稿人问："为什么两个都显著，还要用加权？"你如何回答？
</div>
<details><summary>展开答案</summary>
<div>
**回答要点**：

1. **两个估计回答的问题不同**。非加权估计在"观测到的删失机制"下有效，但若删失依赖预后，它估计的不是因果效应；加权估计在"删失模型正确"下校正了这个偏倚；
2. **方向一致但量级不同**。0.75 vs 0.62，加权后效应更强。这说明被删失者中治疗组与对照组的预后分布不同——若忽略，效应被稀释；
3. **不能只说"都显著所以无所谓"**。显著性不是正确性的证据。若真实 HR 是 0.62，非加权分析的 0.75 会低估获益，影响临床决策与样本量规划；
4. **应同时报告两者**，并说明加权所依赖的假定（删失模型、正性假定），以及敏感性分析（不同 $\phi$ 或不同删失模型）的结果。

**加分点**：指出加权分析的 CI 更宽（0.45–0.86 vs 0.58–0.97），这是校正的代价——IPCW 通常增大方差。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| independent censoring | 独立删失 | $T\perp C\mid x$ |
| non-informative censoring | 非信息性删失 | 独立删失的同义词 |
| dependent censoring | 依赖性删失 | $T$ 与 $C$ 相关 |
| informative censoring | 信息性删失 | 同上 |
| administrative censoring | 行政删失 | 研究截止造成 |
| non-identifiability | 不可识别性 | Tsiatis (1975) |
| sensitivity analysis | 敏感性分析 | 14.2 |
| extreme analysis | 极端分析 | 两个互补的界 |
| risk score | 风险评分 | $\hat\beta'x_i$ |
| censoring score | 删失评分 | $\hat\beta_c'x_i$ |
| dependence parameter | 依赖参数 | $\phi$，相关的上界 |
| sensitivity index | 敏感性指数 | $B(x_0)$，(14.1) |
| relative reduction in median | 中位数的相对减少 | (14.2) |
| inverse probability of censoring weighting (IPCW) | 逆概率删失加权 | 14.3 |
| censoring model | 删失模型 | 终点为删失时间 |
| weighted partial likelihood | 加权偏似然 | (14.4) |
| stabilised weights | 稳定化权重 | $\hat S_{KM}(t)/\hat S_{ci}(t)$ |
| positivity | 正性假定 | $\hat S_{ci}(t)>0$ |
| sandwich variance | 三明治方差 | 稳健方差 |
| log-linear form | 对数线性形式 | (14.5) |
| scale parameter | 尺度参数 | $\lambda$ 或 $\sigma$ |
| shape parameter | 形状参数 | $\gamma=1/\sigma$ |
| rescue medication | 补救用药 | 常见的依赖性删失来源 |
| transplant waiting list | 移植等待名单 | 例 14.1 的场景 |
| UKELD score | 英国终末期肝病评分 | 越高越重 |
| primary biliary cirrhosis | 原发性胆汁性胆管症 | 例 14.1 的疾病 |

---

## 易错点

1. **以为可以"检验"独立删失**。不能。能检验的只是"删失是否与协变量相关"，那不是独立删失的定义。依赖性不可识别（Tsiatis 1975）。

2. **把"删失依赖协变量"当成违反独立删失**。独立删失是**条件**独立；只要给定 $x$ 后 $T\perp C$，就成立。

3. **把两个极端分析当成置信区间**。它们是**假定驱动的界**，不是抽样不确定性。0.55–0.78 不包含"95%"的含义。

4. **极端二用"无穷大"替换删失时间**。KM 在无穷远处无定义。正确做法是用**最长事件时间**。

5. **把 $\phi$ 当成估计值**。$\phi$ 是敏感性分析的**设计参数**，不是从数据估出来的。报告时必须说"在 $\phi=0.3$ 的假定下"。

6. **把 $\phi$ 的范围 $(-0.3,0.3)$ 当成"相关就是 0.3"**。$\phi$ 是相关的**上界**，不是相关系数本身。

7. **敏感性指数里漏掉 $(1-\delta_i)$**。这一项只挑出删失观测；漏掉它会把所有观测都算进去，$B$ 完全错误。

8. **把 (14.1) 的 $e^{\hat\beta_c'x_0}$ 写成 $e^{\hat\beta_c'x_i}$ 放进求和**。$x_0$ 是**要评估的那个人**的协变量，对所有 $i$ 是常数，可以提到求和号外；写成 $x_i$ 就变成"每个人用自己的删失评分"，是另一个量。

9. **IPCW 里用 $\delta$ 而不是 $1-\delta$ 建删失模型**。角色对调是 IPCW 的核心；用错指示变量，权重就变成"死亡概率的倒数"，完全错误。

10. **忘了 $w_i(t)$ 随 $t$ 变化**。权重不是每个人的一个常数，而是每个**区间**一个值。所以必须用计数过程格式。

11. **把 `survreg` 的 $\alpha$ 直接当 $\beta_c$**。$\beta_{cj}=-\alpha_{cj}/\sigma_c$，符号与尺度都要换算。这是 R 与公式之间最容易出错的一步。

12. **用非稳定化权重导致数值爆炸**。$\hat S_{ci}(t)$ 很小时 $w$ 极大。用 $\hat S_{KM}(t)/\hat S_{ci}(t)$ 稳定化，参数估计不变。

13. **以为稳定化权重改变了估计**。$\hat S_{KM}(t)$ 与协变量无关，在偏似然的分子分母中抵消。它只改善数值稳定性。

14. **加权 Cox 不用稳健方差**。删失模型的参数是估出来的，多了一层不确定性。必须用三明治方差。

15. **忽略正性假定**。若某类人在某时刻的删失概率为 0，IPCW 无定义。表现为"某类人全被删失"，此时数据里没有他们的后续信息。

16. **把 IPCW 的结果当成"无假定"的真理**。它依赖删失模型正确。删失模型错了，加权估计也会有偏——只是偏的方向与程度不同于非加权。

17. **用逐步回归挑删失模型的变量**。删失模型的目的是**预测删失概率**，不是解释。Collett 保留了年龄、性别、BMI（都不显著），这是对的。

18. **忘记报告删失原因的构成**。933 / 283 / 380 这样的分解本身就是最重要的敏感性信息。只报"1902 例删失"是不够的。

19. **把肝移植的删失当成普通删失**。接受移植是**竞争事件**（第 12 章）也是**依赖性删失**（本章）——取决于问的问题。问"等待名单上的死亡"时，移植是删失；问"移植后的生存"时，移植是起点。同一件事在不同问题里有不同角色。

20. **把 20 例的复算结果当成 281 例的结论**。本讲的 20 例只用于演示方法与核对表 14.2/14.3；表 14.4 与图 14.3 的数字来自未公开的 281 例。

---

## 复习验收清单

- [ ] 我能写出独立删失的定义 $T\perp C\mid x$，并说明它是条件独立；
- [ ] 我能举出三类依赖性删失的临床场景；
- [ ] 我能解释为什么依赖性删失不可识别（Tsiatis 1975）；
- [ ] 我能说出 ACTG 175 的 933 / 283 / 380 分解，并判断哪些可能依赖；
- [ ] 我能做删失指示变量对协变量的 logistic 回归，并正确解读；
- [ ] 我能画出并解读风险评分 vs 删失评分散点图；
- [ ] 我能执行两个极端分析，并说明它们给出的是界不是 CI；
- [ ] 我能写出 SCL 的 Weibull 生存与删失模型；
- [ ] 我能解释 $\phi$ 是相关的上界，通常取 $(-0.3,0.3)$；
- [ ] 我能写出敏感性指数 (14.1)，并说明它只通过删失评分依赖协变量；
- [ ] 我能推导 (14.2)，并做数值计算；
- [ ] 我能复述例 14.1 的三个读数（1.5→0%、2.2→30%、3.0→>50%）；
- [ ] 我能解释正相关导致高估、负相关导致低估；
- [ ] 我能写出 IPCW 权重 $w_i(t)=1/\hat S_{ci}(t)$ 与加权偏似然 (14.4)；
- [ ] 我能说明为什么删失模型的事件指示是 $1-\delta$；
- [ ] 我能写出 Weibull 删失模型 (14.5)，并完成 $\lambda_c,\gamma_c,\beta_c$ 的换算；
- [ ] 我能解释稳定化权重为什么改变数值稳定性而不改变估计；
- [ ] 我能复述例 14.2 的 1.064 / 1.220 / 1.333；
- [ ] 我能复述例 14.3 的 77% vs 65% 与 UKELD 的 +17%；
- [ ] 我能说明表 14.4 中年龄从显著变为不显著的含义；
- [ ] 我能根据研究背景在极端分析、SCL、IPCW 之间做出选择；
- [ ] 我能识别本章至少 12 个易错点。

---

> **下一讲**：第 15 章回到研究设计阶段，回答"需要多少个事件、多少个患者"。那里的事件数公式本质上是在为本章与第 13 章的偏似然估计量计算**信息量**：事件越多，$\hat\beta$ 的方差越小。而第 15 章对"删失比例"的处理，正是本章独立性假定在设计层面的体现——样本量公式默认删失是独立的，若预期存在依赖性删失，实际信息量会低于设计值。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 14 章编写。表 14.1、14.2、14.3 已与 PDF 原文（纸书 pp. 412–421）逐行核对；表 14.3 的 22 行删失概率与权重用 (14.6) 独立复算，全部吻合到四位小数。表 14.4 与图 14.3 依赖未公开的 281 例原始数据，讲义中一律标注为"书中报告"；20 例的极端分析、风险评分散点与敏感性曲线是本讲的教学计算/重建，已逐处标明，不与书中数字混同。复现细节见 <code>code/chapter-14.R</code> 与 README。</p>
