# 第 11 章　多重填补：引言

> 原书第 11 章，印刷页 235–238（PDF 物理页 260–263）。作者：Michael G. Kenward（伦敦卫生与热带医学院）。
> 这是第 4 部分「多重填补」的**导论章**，只有约 4 页：它交代 MI 的来历、概念定位、两个关键概念（相容性与 proper imputation 的直观）、FCS 与联合模型两条路线，以及 MI 在敏感性分析中的角色。真正的计算细节与理论在下一章（第 12 章）。
> 本讲在忠实讲解这 4 页的同时，加入**明确标注的教学补充**：MI 的三个任务、Rubin 规则、单一填补为什么低估方差、一个可实际运行的 R 例子。教学补充不代表原书第 11 章的立场。

## 学习目标

读完这一讲，你应该能够：

1. 说出 MI 的创立者、最早的手稿（1977）与成书（Rubin, 1987），以及它从调查数据走向生物统计的历史。
2. 解释为什么 MI 常被误认为「只是一种计算技术」，以及为什么概念层面（何时有效、何时无效）比计算层面更重要。
3. 说明 MI 的主要长处：保留完整数据时本会使用的实质模型与估计/方差，再用极简的公式合并结果。
4. 区分**实质模型**（substantive model）与**填补模型**（imputation model），并说明两者的关系为什么关键。
5. 用自己的话定义**相容性**（congeniality），并举出一个相容与一个不相容的例子。
6. 说出 MI 的贝叶斯论证与频率学派评价之间的关系：填补值按贝叶斯范式抽取，方法最终按频率学派标准评判。
7. 说明为什么「填补值须取自恰当的缺失数据模型」是 Rubin 规则简明的代价，也是实践中最难的一步。
8. 比较 FCS 与联合模型两条路线：各自的构造、优点、严格论证的范围与计算负担。
9. 说明 MI 如何用于敏感性分析：通过改动填补模型来改变关于缺失机制的假定。
10. 写出 MI 的三个任务，并用 Rubin 规则合并 $m$ 套分析：$\bar Q$、$\bar U$、$B$、$T$。
11. 解释单一填补为什么低估方差，以及 proper 与 improper 填补的区别（用 `norm.predict` 的 $B=0$ 说明）。
12. 用本章 R 复算的数字说明：均值填补的偏差、回归单一填补的 SE 过小、MI 的方差分解与相对效率。

## 先修检查

- **第 1–2 章**：缺失机制（MCAR/MAR/MNAR）、可忽略性、完整数据与观测数据。MI 的标准论证假定 MAR；若缺失机制是 MNAR，MI 需要敏感性分析（第 5 部分）。
- **第 3–5 章**：似然与贝叶斯。MI 的填补步骤是「从后验预测分布抽缺失值」，这是贝叶斯语言；若对后验预测分布不熟，先回看第 5 章的 5.1–5.2。
- **回归与抽样分布**：知道 $\hat\beta$ 的标准误、$\chi^2$/$t$ 分布、置信区间的构造。
- **R**：本讲用 `mice` 3.19.0（已安装）。若没有 `mice`，11.5 节的公式仍可手算；R 复算部分标注了实际运行环境。

本章的主线可以概括为一句话：**MI 用「多套完整数据」把缺失带来的不确定性显式地变成「填补间方差」，再用 Rubin 规则把它与「填补内方差」合并；它的简明来自实质模型与填补模型的分离，它的风险也来自这两个模型是否相容、填补模型是否恰当。**

---

## 11.1 引言：MI 的来历与定位

### 11.1.1 从调查数据到生物统计

多重填补（multiple imputation, MI）由 Donald Rubin 创立，最早见于他 1977 年为美国社会调查管理局（United States Social Survey Administration）准备的手稿；该手稿作为附录收入 Rubin (1987) 的《Multiple Imputation for Nonresponse in Surveys》。MI 的源头清楚地在**调查数据的分析**之中：原始手稿与随后的著作，都用抽样调查作为发展并论证这一方法的主导范式（虽非唯一范式）。

此后数十年，MI 的应用扩展到许多领域，其中以**生物统计学**最为突出。因此，它今天通常是在基于似然的频率学派范式下被表述的。这一点值得记住：MI 的**抽取**步骤是贝叶斯的，**评价**标准却是频率学派的（置信区间的覆盖率、估计量的偏倚与效率）。两者之间的张力，是理解 MI 的关键。

### 11.1.2 概念层面与计算层面

初次接触 MI 时，人们很容易把它主要看成一种**计算技术**：多数导论一上来就列出实施一次 MI 分析的各个步骤，把它拆成 Rubin 当初所称的若干「任务」（tasks）。这些步骤对用户明显有用，但作者提醒：**要把方法的概念层面与计算层面区分开来**。

- 计算层面回答「怎么做」：怎么抽填补值、抽几套、怎么合并。
- 概念层面回答「什么时候可信」：缺失机制是什么、实质模型与填补模型是否相容、填补模型是否恰当、$m$ 够不够。

要真正用好 MI，重要的是把握其背后的道理，从而懂得 MI 在什么情形下可望表现良好、在什么情形下不然。只会点软件按钮，不足以判断结果是否可信。

### 11.1.3 方法的论证：贝叶斯与频率学派的交织

MI 的论证是**贝叶斯论据与频率学派论据之间一种微妙的交织**，尽管它的表现最终必须放在频率学派范式下评判。具体地说：

- **贝叶斯论据**：给定观测数据与先验，缺失数据的后验预测分布定义了一个合法的填补分布；从它抽取填补值，等价于从后验中抽取「完整数据」。
- **频率学派论据**：把 MI 估计量与它的合并方差看作随机变量，考察其在重复抽样下的偏倚、方差与区间覆盖率。
- **桥梁**：在相容性与 proper imputation 下，两者给出的推断渐近一致（Wang and Robins 1998; Nielsen 2003）。

作者还指出一个容易被忽略的事实：**对任何会考虑使用 MI 的问题，通常都能另外设计出别的分析方法。** MI 的主要长处不是「唯一可行」，而是「能够沿用假如没有缺失数据时本会采用的那套分析」——尤其是其中的估计与方差。这些结果用极为简单的公式加以综合，有时称作 **Rubin 规则**，从而针对不完全数据给出恰当的推断。

在不平凡的情形下，MI 的替代方法往往带有一次性、专门定制的成分，需要相当多的额外工作，超出了一般用户的能耐。MI 的相对简明，除其他因素外，有赖于把**实质模型**与**填补模型**清楚分开：

- **实质模型**（substantive model）：原先为完整数据设定的分析模型，例如 $Y\sim X$ 的线性回归、生存模型、混合效应模型。
- **填补模型**（imputation model）：缺失数据在以观测数据为条件时的条件分布，例如 $f(Y^m\mid Y^o,X)$。

这两个模型之间的关系「关键与否不言而喻」。下一节的相容性就是描述这种关系的概念。

### 11.1.4 相容性：一个关键概念

当两个模型被称作**相容**（congenial）时，便出现了一类重要的 MI 分析（Meng, 1994）。在这类情形下，关于 MI 估计量及其相伴方差的行为，可以得到相当一般的渐近结果（Wang and Robins 1998; Nielsen 2003）。

粗略地说，相容性是指**两个模型都可由同一个更上位的模型导出**；但细究起来比这更微妙。一个常见的相容例子：实质模型是 $Y\sim X$ 的正态线性回归，填补模型是 $f(Y\mid X)$ 的正态回归——两者都由同一个联合正态模型 $f(Y,X)$ 导出。一个常见的不相容例子：实质模型含交互项 $X_1X_2$，而填补模型只含主效应 $X_1+X_2$；此时填补模型无法保留交互信息，合并结果会有偏。

不过，MI 的一些重要用途确实**要求不相容的模型**（例如实质模型是非线性的，而填补模型是线性的）；此时对该方法的论证就更多依靠经验结果与类比论证。相容性是使用 MI 的人需要领会的另一个关键概念。第 12 章会详细交代计算步骤与这些概念问题。

### 交互演示：图 11.1　MI 的三个任务

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.1　MI 的三个任务：填补、分析、合并</p>
    <p class="viz-sub">教学补充（原书第 11 章只提到 Rubin 的「tasks」，未展开公式）。选择步骤，查看该步的输入、输出与关键公式；公式中的 Q 为感兴趣的标量参数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="step111">当前步骤</label>
        <select id="step111">
          <option value="1" selected>1 填补（imputation）</option>
          <option value="2">2 分析（analysis）</option>
          <option value="3">3 合并（pooling）</option>
        </select>
      </div>
    </div>
    <div id="fig111"></div>
    <div class="viz-readout" id="readout111"></div>
  </div>
</div>
<script>
(function () {
  var BOXES = [
    { x: 0.3, w: 1.75, title: "1 填补", sub: "抽 m 套完整数据" },
    { x: 2.35, w: 1.75, title: "2 分析", sub: "每套用原模型" },
    { x: 4.40, w: 1.75, title: "3 合并", sub: "Rubin 规则" }
  ];
  var COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];

  function init() {
    var host = document.getElementById("fig111");
    var step = document.getElementById("step111");
    var readout = document.getElementById("readout111");
    if (!host || !step || !window.MDM) return;

    function draw() {
      var k = parseInt(step.value, 10) - 1;
      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 26, right: 20, bottom: 46, left: 30 },
        xDomain: [0, 6.4],
        yDomain: [0, 3.6],
        xTickValues: [],
        yTickValues: [],
        xFormat: function () { return ""; },
        yFormat: function () { return ""; },
        xLabel: "",
        yLabel: ""
      });
      C.setScales([0, 1], [0, 1]).axes();

      for (var i = 0; i < 3; i++) {
        var b = BOXES[i];
        var on = i === k;
        C.rect(b.x, 2.05, b.w, 1.05, {
          color: on ? COLORS[i] : "var(--surface-2)",
          opacity: on ? 0.18 : 0.7,
          stroke: on ? COLORS[i] : "var(--line)",
          strokeWidth: on ? 2 : 1,
          radius: 8
        });
        C.text(C.x(b.x + b.w / 2), C.y(2.72), b.title, {
          anchor: "middle", baseline: "middle",
          color: on ? COLORS[i] : "var(--ink-2)",
          size: 16, weight: 700
        });
        C.text(C.x(b.x + b.w / 2), C.y(2.33), b.sub, {
          anchor: "middle", baseline: "middle",
          color: "var(--ink-3)", size: 11
        });
      }

      var arrow = function (x0, x1) {
        C.line([[x0, 2.58], [x1, 2.58]], { color: "var(--line-strong)", width: 1.6 });
        C.line([[x1 - 0.10, 2.66], [x1, 2.58]], { color: "var(--line-strong)", width: 1.6 });
        C.line([[x1 - 0.10, 2.50], [x1, 2.58]], { color: "var(--line-strong)", width: 1.6 });
      };
      arrow(2.08, 2.33);
      arrow(4.13, 4.38);

      var lines = [
        ["输入：观测数据、填补模型", "输出：m 套完整数据", "要点：填补值要带参数不确定性"],
        ["输入：m 套完整数据、实质模型", "输出：m 组估计与方差", "要点：每套独立分析，模型不变"],
        ["输入：m 组估计与方差", "输出：一个合并估计与区间", "要点：T = Ubar + (1+1/m)B"]
      ];
      for (var j = 0; j < 3; j++) {
        C.text(C.x(0.35), C.y(1.55 - 0.36 * j), lines[k][j], {
          anchor: "start", baseline: "middle",
          color: j === 0 ? "var(--ink)" : "var(--ink-2)", size: 12
        });
      }

      var msgs = [
        "第 1 步：从缺失数据的后验预测分布抽 m 套填补。记第 k 套的填补为 Y^(k)，k = 1..m。原书强调，这一步必须按贝叶斯范式、从恰当的缺失数据模型抽取；这是 Rubin 规则简明的代价，也是实践中最难的一步。",
        "第 2 步：对每套完整数据用**同一个**实质模型分析，得到 Qhat_k 与 U_k（Q 的估计与方差）。实质模型就是没有缺失时本来会用的模型；MI 的长处正是保留它。",
        "第 3 步：Rubin 规则。Qbar = (1/m)ΣQhat_k；Ubar = (1/m)ΣU_k；B = (1/(m-1))Σ(Qhat_k − Qbar)^2；T = Ubar + (1+1/m)B。区间用 t 分布，自由度由 Ubar、B、m 与完整数据自由度决定。"
      ];
      readout.innerHTML = msgs[k];
    }

    step.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 11.1 的读法：依次选择三步，注意每步的输入与输出如何衔接。第 1 步的输出是第 2 步的输入，第 2 步的输出是第 3 步的输入；三步之间没有回头路。最容易被跳过的是第 1 步的「参数不确定性」：如果只抽一套、或抽多套但都用同一个点估计，后面的 Rubin 规则就没有东西可合并。

---

## 11.2 相容性、proper imputation 与方差

### 11.2.1 相容性的直觉

11.1.4 节已经给出定义：两个模型都可由同一个更上位的模型导出。这里补一个操作性的判断方法：

1. 写出实质模型所隐含的完整数据联合分布（若实质模型是回归，通常还需要协变量的边际分布）。
2. 写出填补模型所隐含的联合分布。
3. 问：是否存在一个联合模型，使两者都是它的边际或条件？若存在，相容；否则不相容。

相容性的重要性在于：在相容且 proper 的填补下，MI 估计量的偏倚、方差与区间覆盖率有一般的渐近保证；不相容时，这些保证不再成立，只能靠模拟或经验论证。原书说「细究起来比这更微妙」，因为相容性还涉及估计方法（例如实质模型用惩罚样条、填补模型用线性回归）与参数化方式是否匹配。

### 11.2.2 为什么单一填补低估方差

**教学补充**。设完整数据分析给出估计 $\hat Q$ 与方差 $U$。单一填补把缺失值填成一个数（均值、回归预测值、随机抽取的一次），然后像完整数据一样分析，得到 $\hat Q_{SI}$ 与 $U_{SI}$。问题在于：

- 填补值本身有不确定性（来自缺失数据不可知，也来自填补模型参数未知）。
- 单一填补把填补值当成**已知的观测值**，因此 $U_{SI}$ 只反映「填补后数据」的抽样变异，不包含「填补值可能不同」的变异。
- 结果：点估计可能无偏（若填补模型正确），但标准误偏小，置信区间的覆盖率低于名义水平。

MI 用 $m$ 套填补把这份不确定性显式化：$B$ 度量「如果换一套填补，估计会变多少」，$(1+1/m)B$ 把它加到总方差 $T$ 上。$m$ 越大，$(1+1/m)$ 越接近 1，但 $B$ 本身的估计也越稳定。原书第 12 章会给出完整的公式与自由度。

### 交互演示：图 11.2　方差分解：单一填补、完整病例与 MI

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.2　方差分解：单一填补、完整病例与 MI</p>
    <p class="viz-sub">数值来自本章 R 复算第 1 节（斜率 beta1，N = 300，约 39% 缺失；教学构造，非原书数据）。MI 的柱由「填补内方差 Ubar」与「填补间方差 (1+1/m)B」堆叠；拖动 m 看填补次数的影响。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="m112">填补次数 m：<output id="m112-out">20</output></label>
        <input type="range" id="m112" min="2" max="100" step="1" value="20">
      </div>
    </div>
    <div id="fig112"></div>
    <div class="viz-readout" id="readout112"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>完整病例</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>单一回归填补</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>MI 填补内 Ubar</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>MI 填补间 (1+1/m)B</span>
    </div>
  </div>
</div>
<script>
(function () {
  var CC = 0.007639;
  var SINGLE = 0.002381;
  var UBAR = 0.003937;
  var B = 0.005003;

  function init() {
    var host = document.getElementById("fig112");
    var mIn = document.getElementById("m112");
    var mOut = document.getElementById("m112-out");
    var readout = document.getElementById("readout112");
    if (!host || !mIn || !window.MDM) return;

    function draw() {
      var m = parseInt(mIn.value, 10);
      mOut.textContent = m;
      var between = (1 + 1 / m) * B;
      var total = UBAR + between;
      var ymax = 0.0125;
      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 26, right: 20, bottom: 62, left: 64 },
        xDomain: [-0.6, 2.6],
        yDomain: [0, ymax],
        yTicks: 5,
        xTickValues: [0, 1, 2],
        xFormat: function () { return ""; },
        yFormat: function (v) { return MDM.fmt(v, 3); },
        yLabel: "方差",
        xLabel: ""
      });
      C.setScales([0, 2], [0, ymax]).axes();

      C.rect(-0.28, 0, 0.56, CC, { color: "var(--series-1)", opacity: 0.9, radius: 3 });
      C.rect(0.72, 0, 0.56, SINGLE, { color: "var(--series-2)", opacity: 0.9, radius: 3 });
      C.rect(1.72, 0, 0.56, UBAR, { color: "var(--series-3)", opacity: 0.9, radius: 0 });
      C.rect(1.72, UBAR, 0.56, between, { color: "var(--series-4)", opacity: 0.75, radius: 0 });

      var labels = ["CC", "单一填补", "MI"];
      for (var i = 0; i < 3; i++) {
        C.text(C.x(i), C.H - C.m.bottom + 20, labels[i], {
          anchor: "middle", baseline: "top", color: "var(--ink-2)", size: 11
        });
      }
      C.text(C.x(0), C.y(CC) - 7, "SE " + MDM.fmt(Math.sqrt(CC), 3), {
        anchor: "middle", baseline: "bottom", color: "var(--ink)", size: 10
      });
      C.text(C.x(1), C.y(SINGLE) - 7, "SE " + MDM.fmt(Math.sqrt(SINGLE), 3), {
        anchor: "middle", baseline: "bottom", color: "var(--ink)", size: 10
      });
      C.text(C.x(2), C.y(total) - 7, "SE " + MDM.fmt(Math.sqrt(total), 3), {
        anchor: "middle", baseline: "bottom", color: "var(--ink)", size: 10
      });

      var t20 = UBAR + (1 + 1 / 20) * B;
      var chg = 100 * (total - t20) / t20;
      readout.innerHTML = "m = " + m + "：Ubar = " + MDM.fmt(UBAR, 6) +
        "，B = " + MDM.fmt(B, 6) +
        "，(1+1/m)B = " + MDM.fmt(between, 6) +
        "，T = " + MDM.fmt(total, 6) +
        "，SE = " + MDM.fmt(Math.sqrt(total), 4) + "。" +
        (Math.abs(chg) < 0.005
          ? " 这正是 m=20 的基准。"
          : " 与 m=20 相比，T " + (chg < 0 ? "下降 " : "上升 ") +
            MDM.fmt(Math.abs(chg), 2) + "%。") +
        " m 从 20 增到 100 只带来很小的方差变化，但更大的 m 让 B 的估计更稳定。";
    }

    mIn.addEventListener("input", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 11.2 的读法：三根柱子分别代表三种做法对同一个斜率参数的方差。完整病例的方差（0.007639，SE 0.0874）并不小，因为它丢弃了 39% 的个体；单一回归填补的方差（0.002381，SE 0.0488）小得诱人，却把填补值当成已知，覆盖率会不足；MI 的总方差（0.009190，SE 0.0959）由填补内（0.003937）与填补间（0.005253）两部分组成，后者正是单一填补缺失的那一块。拖动 m 会改变 $(1+1/m)B$：m 越大，这一项越接近 $B$，但下降很慢——这正是「m=20 通常够用，m=100 收益有限」的算术来源。

---

## 11.3 填补值的抽取：FCS 与联合模型

### 11.3.1 为什么这是难点

Rubin 规则的简明，确实有赖于一条要求：**填补值须按贝叶斯范式、取自一个恰当的缺失数据模型**。正是程序中的这一环节，通常给用户带来最多的挑战。原因在于：

- 许多问题里，数个类型不同的变量都有缺失：连续型、二元、有序、计数、生存时间。
- 原则上，这些变量需要**联合建模**；联合模型要能同时容纳不同类型的边际与关联。
- 若原始数据带有结构（层次结构、纵向结构、聚类），模型还必须把这种结构容纳进来。
- 在不平凡的情形下，这会是一个复杂问题。

因此，近来关于 MI 的大量研究都致力于「如何抽取合适的填补值」。作者把这些方法归为两大类型，每类各有利弊。

### 11.3.2 完全条件设定（FCS）

第一类是**完全条件设定**（Fully Conditional Specification, FCS）。它不去构造所需的联合模型，而是：

1. 对每一个部分观测的变量设定一个**单变量填补模型**；
2. 把其余变量（无论完整还是不完整）中的部分或全部作为协变量纳入；
3. 用一个 **Gibbs 型抽样程序**，从各部分观测变量的联合分布中抽取填补值。

优点：

- 单变量模型相对容易构造（连续变量用线性回归、二元变量用 logistic、有序变量用比例优势）；
- 抽样过程只需反复拟合这些模型，计算上有许多优点；
- 在形形色色的实际情形中确实表现得不错。

局限：

- 除了那些条件分布与联合分布**已知相容**的极受限情形——即由多元高斯分布或饱和对数线性模型导出的情形——它**没有严格的论证**；
- 目前的主要局限在**带结构的数据**：简单的成簇问题已有修正版本，但更复杂的多水平结构没有可用版本。

第 13 章对 FCS 有详尽论述。

### 11.3.3 联合模型

另一类进路为各种类型结局的**联合分布**设定一个定义良好的多水平模型，并对非连续型结局在一个**潜多元高斯结构**上加以构造。

优点：

- 分布上的严格性：联合模型定义了合法的联合分布，填补值从它抽取；
- 高度灵活：可以把缺失数据问题的范围拓展到测量误差、数据连锁（data linkage）等情形。

代价：

- 计算要求高得多；
- 实际使用非常依赖高效的实现。

第 14 章是这一进路的主题。

### 交互演示：图 11.3　FCS 与联合模型：两条路线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.3　FCS 与联合模型：两条路线</p>
    <p class="viz-sub">教学补充。选择路线，查看其构造、优点与局限；内容依据原书第 11 章 11.1 节末两段与第 13、14 章的分工。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="route113">路线</label>
        <select id="route113">
          <option value="fcs" selected>FCS：逐变量条件模型</option>
          <option value="joint">联合模型：多元分布</option>
        </select>
      </div>
    </div>
    <div id="fig113"></div>
    <div class="viz-readout" id="readout113"></div>
  </div>
</div>
<script>
(function () {
  var BOXES = [
    { x: 0.35, w: 2.75, title: "FCS", sub: "每个变量一个单变量模型 + Gibbs", color: "var(--series-1)" },
    { x: 3.30, w: 2.75, title: "联合模型", sub: "多元分布（潜高斯结构）", color: "var(--series-2)" }
  ];

  function init() {
    var host = document.getElementById("fig113");
    var route = document.getElementById("route113");
    var readout = document.getElementById("readout113");
    if (!host || !route || !window.MDM) return;

    function draw() {
      var fcs = route.value === "fcs";
      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 26, right: 20, bottom: 46, left: 30 },
        xDomain: [0, 6.4],
        yDomain: [0, 3.6],
        xTickValues: [],
        yTickValues: [],
        xFormat: function () { return ""; },
        yFormat: function () { return ""; }
      });
      C.setScales([0, 1], [0, 1]).axes();

      for (var i = 0; i < 2; i++) {
        var b = BOXES[i];
        var on = (i === 0) === fcs;
        C.rect(b.x, 2.15, b.w, 1.05, {
          color: on ? b.color : "var(--surface-2)",
          opacity: on ? 0.16 : 0.7,
          stroke: on ? b.color : "var(--line)",
          strokeWidth: on ? 2 : 1,
          radius: 8
        });
        C.text(C.x(b.x + b.w / 2), C.y(2.83), b.title, {
          anchor: "middle", baseline: "middle",
          color: on ? b.color : "var(--ink-2)",
          size: 18, weight: 700
        });
        C.text(C.x(b.x + b.w / 2), C.y(2.38), b.sub, {
          anchor: "middle", baseline: "middle",
          color: "var(--ink-3)", size: 10.5
        });
      }

      var lines = fcs
        ? ["构造：Y_j | Y_(-j), X 的单变量模型，逐个变量轮换",
           "抽样：Gibbs，反复拟合各单变量模型",
           "优点：灵活、计算简单、实践表现好",
           "局限：严格论证仅限高斯/饱和对数线性等相容情形；复杂多水平结构无现成版本"]
        : ["构造：为 (Y_1,...,Y_p) 设定一个联合多水平模型",
           "非连续结局：潜多元高斯结构",
           "优点：分布严格；可扩展到测量误差、数据链接",
           "局限：计算要求高；依赖高效实现"];
      for (var j = 0; j < 4; j++) {
        C.text(C.x(0.35), C.y(1.62 - 0.34 * j), lines[j], {
          anchor: "start", baseline: "middle",
          color: j === 0 ? "var(--ink)" : "var(--ink-2)", size: 11
        });
      }

      readout.innerHTML = fcs
        ? "FCS：不构造联合模型，而是对每个部分观测变量设定单变量填补模型，把其余变量作为协变量，再用 Gibbs 抽样。第 13 章详述。"
        : "联合模型：为所有结局设定一个联合分布（非连续结局通过潜高斯结构），从联合模型抽填补。第 14 章详述。";
    }

    route.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 11.3 的读法：两条路线的差别不在「谁更现代」，而在**你愿意把假定放在哪里**。FCS 把假定放在每个单变量条件模型上，灵活但难以严格论证；联合模型把假定放在一个联合分布上，论证清楚但计算与建模负担重。选择取决于数据类型、结构复杂度、以及你能否为联合模型找到可信的设定。

---

## 11.4 敏感性分析中的 MI

正如本手册第 5 部分将要展开的，敏感性分析在缺失数据的处理中扮演重要角色。Rubin 早在 MI 发展初期就指出了它在敏感性分析上的潜力（Rubin, 1987, 第 6 章）。

机制很清楚：**填补模型与实质模型相互分离**，使用户能够通过改动填补模型来变换关于缺失数据机制的假定，进而考察这些不同选择对结论的影响。例如：

- 在 MAR 填补的基础上，给缺失值的预测加上一个偏移 $\delta$（delta adjustment），模拟 MNAR；
- 改变填补模型中与缺失机制相关的变量；
- 用不同的先验或不同的填补方法（FCS vs 联合模型）重复分析。

这些做法可以用多种方式实现，其中若干方式在第 19 章（结合多重填补的敏感性分析）中探讨。第 11 章只点到为止，但这一点很重要：**MI 不只是一种「处理缺失」的技术，也是一种「探索假定」的框架**。单一填补很难做到这一点，因为它只给出一套数；MI 的多套填补天然适合「在多个假定下重复」。

---

## 教学补充 11.A　Rubin 规则与 proper imputation

这一节把图 11.1 第 3 步的公式写全，并用本章 R 复算的数字做一次手算。原书第 11 章没有展开这些公式；它们属于第 12 章的内容，这里作为「先看一眼」的预览。

### 11.A.1 三个任务与合并公式

设第 $k$ 套填补数据（$k=1,\ldots,m$）给出的估计为 $\hat Q_k$，其方差估计为 $U_k$。Rubin 规则：

$$
\bar Q=\frac1m\sum_{k=1}^m\hat Q_k,
\qquad
\bar U=\frac1m\sum_{k=1}^m U_k,
$$

$$
B=\frac1{m-1}\sum_{k=1}^m(\hat Q_k-\bar Q)^2,
\qquad
T=\bar U+\left(1+\frac1m\right)B.
$$

- $\bar Q$：合并点估计。
- $\bar U$：**填补内方差**（within-imputation variance），反映「如果数据完整」时的抽样变异。
- $B$：**填补间方差**（between-imputation variance），反映「换一套填补，估计会变多少」。
- $T$：总方差。$(1+1/m)$ 是因为 $\bar Q$ 本身只基于 $m$ 套填补，$B$ 的估计有额外的不确定性。

区间估计用 $t$ 分布：$(\bar Q\pm t_{\nu,1-\alpha/2}\sqrt T)$。自由度 $\nu$ 的完整公式（Barnard–Rubin）涉及 $\bar U$、$B$、$m$ 与完整数据自由度；大样本下常用

$$
\nu\approx(m-1)\left[1+\frac{\bar U}{(1+1/m)B}\right]^2.
$$

**手算（本章 R 复算，斜率 $\beta_1$）**：$\bar U=0.003937$，$B=0.005003$，$m=20$。

$$
T=0.003937+1.05\times0.005003=0.003937+0.005253=0.009190,
\qquad
\sqrt T=0.0959.
$$

- 填补间方差占总方差的比例：$0.005253/0.009190=0.5716$。这就是 $\lambda$（fraction of missing information）的一种估计；`mice` 报告的 $\lambda=0.5716$、fmi $=0.5916$。
- 朴素自由度：$(20-1)[1+0.003937/0.005253]^2=19\times(1.7495)^2=58.2$。`mice` 用 Barnard–Rubin 校正后报告 $39.87$；两者都远大于 20，说明 $m=20$ 对这一参数已经够用。
- 相对效率：$\mathrm{RE}=(1+\lambda/m)^{-1}$。$m=5$ 时 $0.897$，$m=20$ 时 $0.972$，$m=100$ 时 $0.994$。这就是「$m=20$ 通常够用」的算术依据。

### 11.A.2 proper 与 improper 填补

**proper imputation** 粗略地说，是指填补值从「参数的後验 × 缺失数据的后验预测分布」中抽取，并且抽取过程反映了全部相关的不确定性。**improper** 填补则遗漏了其中一部分。常见的 improper 做法：

- 用点估计填补（均值、回归预测值），不加残差；
- 加残差但不抽参数（把参数点估计当作真值）；
- 抽参数但不加残差；
- 多套填补完全相同（等价于单一填补的复制）。

本章 R 复算第 2 节用 `mice` 的三种方法做了对比：

| 方法 | 含义 | $B$（$\beta_1$） | $\lambda$ |
|---|---|---|---|
| `norm` | 贝叶斯线性回归：抽参数 + 加残差（proper） | 0.002674 | 0.4156 |
| `norm.predict` | 只用预测均值，不加残差（improper） | 0.000000 | 0.0000 |
| `norm.nob` | 加残差但不抽参数（近似 proper） | 0.001505 | 0.2882 |

`norm.predict` 的 $B$ 恰为 0：所有填补集相同，只是单一填补的复制。此时 Rubin 规则退化为「填补内方差」，不会计入填补间变异——这正是单一填补低估方差的另一种说法。

### 11.A.3 单一填补的两个误差来源

把单一填补的误差拆开，可以更清楚地看到 MI 在补什么：

1. **抽样误差**：即使数据完整，$\hat Q$ 也会因样本不同而变；这部分由 $U$ 反映。
2. **填补误差**：给定观测数据，缺失值仍有不确定性；即使填补模型完全正确，换一套填补，$\hat Q$ 也会变。这部分由 $B$ 反映。

单一填补只保留第 1 部分，把第 2 部分当成 0；MI 把两部分相加。严格地说，填补误差还可以再分为「参数不确定性」与「缺失值本身的随机性」，proper 填补两者都抽，improper 填补可能只抽后者。

---

## 案例：一个教学数据的 MI 流程

**教学构造，非原书数据。** 这一节用一个 $N=300$ 的数据集，把 MI 的流程走一遍。数据生成：

$$
X\sim N(1,1),
\qquad
Y=1+2X+\varepsilon,\quad \varepsilon\sim N(0,1),
$$

缺失机制为 MAR：

$$
\operatorname{logit}P(R=1\mid X)=a+1.2X,
$$

$a$ 校准到约 60% 观测。实际观测 183 人，缺失 117 人（39.0%）。

四种做法：

1. **完整数据**（oracle）：$Y\sim X$ 的 OLS，$\hat\beta_0=1.0455$，$\hat\beta_1=2.0007$，SE 为 0.0860/0.0628。
2. **完整病例**：只用 183 个观测者，$\hat\beta_0=1.0163$，$\hat\beta_1=2.0247$，SE 为 0.1380/0.0874。点估计接近完整数据（因为缺失只依赖已观测的 $X$，且分析模型包含 $X$），但 SE 明显更大。
3. **均值单一填补**：把缺失 $Y$ 填成观测 $Y$ 的均值，$\hat\beta_0=2.6573$，$\hat\beta_1=1.0381$。**严重有偏**：均值填补忽略了 $X$，把所有缺失个体都放在同一条水平线上，斜率被压平，截距被抬高。
4. **回归单一填补**：用 $\hat Y=\hat\beta_0+\hat\beta_1X$ 填缺失，点估计与 CC **完全相同**（1.0163/2.0247）。这是线性模型的一个精确性质：填补值落在 CC 回归线上，再跑 OLS 会回到同一条线。但 SE 只有 0.0668/0.0488，明显小于完整数据的 0.0860/0.0628——它把填补值当成已知观测，低估了方差。
5. **MI（m=20，`norm`）**：$\hat\beta_0=1.0092$，$\hat\beta_1=2.0217$，SE 为 0.1590/0.0959。点估计与完整数据/CC 接近；SE 比单一填补大，因为它计入了填补间方差。在这个样本中 MI 的 SE 甚至略大于 CC，原因是缺失比例高、$\lambda$ 大（0.71/0.57），MI 诚实地反映了「缺失信息很多」；不要据此认为 MI 一定比 CC 方差小。

这个案例的结论：**MI 的价值不在于「点估计更准」（在分析模型正确且 MAR 时 CC 也可以无偏），而在于（a）使用全部个体，（b）用 $B$ 正确计入填补不确定性，（c）保留原本的分析模型。** 均值填补的灾难则提醒我们：填补模型必须包含与缺失机制和结局都相关的变量。

---

## R 复算

### 计算设置

- 环境：R 4.6.0（`/Users/lerist/work/Rlib`），`mice` 3.19.0；未使用 Stata/SAS。
- 脚本：`code/chapter-11.R`，已实际运行（退出码 0）。下面的输出是**这一次运行**的原样粘贴。
- 数据：$N=300$，$X\sim N(1,1)$，$Y=1+2X+N(0,1)$，MAR 缺失约 39%。**教学构造，非原书数据。**
- 第 1 节比较完整数据、CC、均值填补、回归填补与 MI；第 2 节比较 proper/improper 三种 `mice` 方法；第 3 节给出相对效率与 $m$ 的关系。

### 运行结果

```text
== 1. 完整数据、完整病例、单一填补与多重填补 ==
观测比例：0.610；缺失 117 人

各方法的回归系数（SE）：
方法                beta0      beta1     SE(b0)     SE(b1)
完整数据         1.0455     2.0007     0.0860     0.0628
完整病例         1.0163     2.0247     0.1380     0.0874
均值单一填补     2.6573     1.0381     0.1044     0.0763
回归单一填补     1.0163     2.0247     0.0668     0.0488
多重填补 m=20     1.0092     2.0217     0.1590     0.0959

Rubin 方差分解（m=20）：
参数         Ubar          B          T       df   lambda      fmi
beta0      0.007380   0.017061   0.025294    26.33   0.7082   0.7281
beta1      0.003937   0.005003   0.009190    39.87   0.5716   0.5916
检查 T = Ubar + (1+1/m)B：beta0 的差 = 0.00e+00，beta1 的差 = 0.00e+00

前 3 个缺失个体的 3 套填补值（Y 列）：
第 1 套：  1.422  -0.187   2.229
第 2 套： -0.310  -0.537   1.520
第 3 套： -2.731  -0.949  -0.019

== 2. proper 与 improper 填补：norm vs norm.predict vs norm.nob ==
norm         beta1 2.0067；Ubar 0.003948；B 0.002674；T 0.006756；lambda 0.4156
norm.predict beta1 2.0247；Ubar 0.002379；B 0.000000；T 0.002379；lambda 0.0000
norm.nob     beta1 2.0234；Ubar 0.003903；B 0.001505；T 0.005484；lambda 0.2882
说明：norm.predict 的 B 恰为 0：所有填补集相同，只是单一填补的复制；
      此时 Rubin 规则退化为「填补内方差」，不会计入填补间变异。

== 3. 相对效率与填补次数 m ==
以 beta1 的 lambda = 0.5716 为例：
     m   相对效率
     2         0.7777
     5         0.8974
    10         0.9459
    20         0.9722
    50         0.9887
   100         0.9943
说明：相对效率 = (1 + lambda/m)^{-1}；lambda 越大、m 越小时损失越明显。
```

### 结果解读

**第 1 节：三种「填补」的差别。** 完整数据的 SE（0.0860/0.0628）是基准。CC 的点估计接近完整数据，但 SE 放大到 0.1380/0.0874，因为它丢弃了 39% 的个体。均值填补的截距 2.6573、斜率 1.0381 与真值（1, 2）相差极远：它把缺失值都填成观测均值，抹掉了 $X$ 与 $Y$ 的关系。回归单一填补的点估计与 CC 完全相同（1.0163/2.0247），这是线性模型的精确性质；但 SE 只有 0.0668/0.0488，比完整数据还小，说明它把填补值当成了已知观测，方差被低估。MI 的点估计 1.0092/2.0217 与完整数据接近，SE 0.1590/0.0959 则把填补间方差计入。这个样本中 MI 的 SE 略大于 CC，原因见下。

**Rubin 分解：$\lambda$ 与 fmi。** 截距的 $\bar U=0.007380$、$B=0.017061$、$T=0.025294$，$\lambda=0.7082$；斜率的 $\bar U=0.003937$、$B=0.005003$、$T=0.009190$，$\lambda=0.5716$。截距的缺失信息更大，因为缺失与 $X$ 相关，观测者的 $X$ 分布偏向高值，截距更难识别。$T$ 的公式精确成立（差为 0）。MI 的 SE 略大于 CC，正是因为 $\lambda$ 高：把「缺失信息」诚实地计入后，总方差并不比 CC 小；MI 的收益是使用了全部个体，而不是无条件地缩小 SE。

**三套填补值差异很大。** 前 3 个缺失个体的 $Y$ 在三套填补中分别为 $(1.422,-0.187,2.229)$、$(-0.310,-0.537,1.520)$、$(-2.731,-0.949,-0.019)$。同一缺失个体在不同填补中可以从正变负——这就是填补间方差的来源，也是单一填补无法反映的。

**第 2 节：proper 与 improper。** `norm` 的 $B=0.002674$、$\lambda=0.4156$；`norm.predict` 的 $B=0$、$\lambda=0$；`norm.nob` 的 $B=0.001505$、$\lambda=0.2882$。`norm.predict` 的多套填补完全相同，因此「填补间方差」为 0；它名义上跑了 $m=20$ 次，实质上仍是单一填补。这提醒我们：**m 的大小不等于 MI 的质量；关键在于每套填补是否独立地反映了参数与缺失值的不确定性。**

**第 3 节：m 的选择。** 以 $\lambda=0.5716$ 为例，相对效率从 $m=5$ 的 0.8974 升到 $m=20$ 的 0.9722、$m=100$ 的 0.9943。收益递减：从 5 增到 20 提升 0.075，从 20 增到 100 只提升 0.022。这解释了实践中的常见建议：$m=20$ 通常够用；若 $\lambda$ 很大或需要稳定的 $B$，可以增加到 50–100。

**环境说明**：R 4.6.0；`mice` 3.19.0；只使用 base R 与 `mice`；没有使用 Stata/SAS。所有输出为脚本本次运行的原样粘贴。`mice` 的 `norm` 方法使用贝叶斯线性回归（抽参数 + 加残差），`norm.predict` 只用预测均值，`norm.nob` 加残差但不抽参数；三者的具体实现见 `mice` 文档，本讲不展开。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　三个任务</div>
<p>写出 MI 的三个任务，并说明每个任务的输入与输出。为什么第 1 步的「参数不确定性」不能被第 2 步的分析补偿？</p>
<details><summary>展开答案</summary>
<div><p>第 1 步填补：输入观测数据与填补模型，输出 m 套完整数据；第 2 步分析：输入每套完整数据与实质模型，输出 m 组 $\hat Q_k,U_k$；第 3 步合并：输入 m 组估计与方差，输出 $\bar Q,T$ 与区间。第 2 步只对「给定的填补」做分析，它无法知道填补值本身可能不同；如果第 1 步没有抽参数不确定性，$B$ 会偏小（甚至为 0），第 3 步就没有东西可合并。参数不确定性必须在填补步骤中体现，不能靠后续分析补回来。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　均值填补为什么有偏</div>
<p>用本章模拟的数字解释：为什么均值填补的截距从 1.05 抬到 2.66、斜率从 2.00 压到 1.04？若缺失机制是 MCAR 且只关心 $E(Y)$，均值填补还会有同样的偏差吗？</p>
<details><summary>展开答案</summary>
<div><p>本例中缺失与 $X$ 正相关（$X$ 大的人更容易被观测）。均值填补把缺失 $Y$ 都填成观测 $Y$ 的均值，等于假定缺失者的 $Y$ 与观测者同均值，且与 $X$ 无关。高 $X$ 的缺失者本应有高 $Y$，却被填成中等值，低 $X$ 的缺失者本应有低 $Y$，也被填成中等值；这压平了 $Y$ 与 $X$ 的斜率，并抬高截距。若 MCAR 且只估计 $E(Y)$，均值填补是无偏的（缺失者与观测者同分布），但方差仍被低估；若估计回归系数，即使 MCAR，均值填补也会压平斜率（除非斜率恰为 0）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　单一填补为什么低估方差</div>
<p>把单一填补的误差分为「抽样误差」与「填补误差」。说明为什么回归单一填补的 SE（0.0488）反而小于完整数据的 SE（0.0628）。</p>
<details><summary>展开答案</summary>
<div><p>抽样误差是即使数据完整也会有的变异，由 $U$ 反映；填补误差是给定观测数据后缺失值仍可能不同的变异，由 $B$ 反映。回归单一填补用 $\hat Y=\hat\beta_0+\hat\beta_1X$ 填缺失，填补值恰好落在 CC 回归线上，残差为 0；随后跑 OLS 时，这些点不贡献残差平方和，残差方差被低估，SE 因此比完整数据还小。它不是「更精确」，而是「漏算了一项方差」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　Rubin 规则手算</div>
<p>取 $\bar U=0.003937$、$B=0.005003$、$m=20$。计算 $T$、$\sqrt T$、$\lambda=(1+1/m)B/T$，以及朴素自由度 $(m-1)[1+\bar U/((1+1/m)B)]^2$。再算 $m=5$ 与 $m=100$ 的相对效率。</p>
<details><summary>展开答案</summary>
<div><p>$(1+1/20)B=1.05\times0.005003=0.005253$；$T=0.003937+0.005253=0.009190$；$\sqrt T=0.0959$；$\lambda=0.005253/0.009190=0.5716$。朴素自由度：$19\times[1+0.003937/0.005253]^2=19\times(1.7495)^2=58.2$。相对效率：$m=5$ 时 $(1+0.5716/5)^{-1}=0.8974$；$m=100$ 时 $(1+0.5716/100)^{-1}=0.9943$。`mice` 报告的 df 为 39.87，低于朴素值，因为它用了 Barnard–Rubin 小样本校正。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　proper 与 improper</div>
<p>解释 `norm`、`norm.predict`、`norm.nob` 三种方法分别在抽什么。为什么 `norm.predict` 的 $B$ 恰为 0？如果一篇论文写「我们做了 m=50 的多重填补」，你会追问什么？</p>
<details><summary>展开答案</summary>
<div><p>`norm`：从参数后验抽参数，再从条件正态加残差（proper）；`norm.predict`：只用预测均值，不抽参数、不加残差（improper）；`norm.nob`：加残差但不抽参数（忽略参数不确定性，近似 proper 但不完全）。`norm.predict` 的每套填补都等于同一个预测均值，所有填补集相同，故填补间方差 $B=0$。若论文只说 m=50，应追问：用了什么填补模型、是否 proper、每套填补是否独立抽取、$B$ 与 $\lambda$ 是多少、是否报告了 $T$ 的分解。m 大不代表 MI 正确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　相容性</div>
<p>判断下列组合是否相容，并说明理由：(a) 实质模型 $Y\sim X_1+X_2$，填补模型 $Y\sim X_1+X_2$；(b) 实质模型 $Y\sim X_1+X_2+X_1X_2$，填补模型 $Y\sim X_1+X_2$；(c) 实质模型是 Cox 模型，填补模型是线性回归。</p>
<details><summary>展开答案</summary>
<div><p>(a) 相容：两者可由联合正态 $(Y,X_1,X_2)$ 导出。(b) 不相容：填补模型漏掉交互项，无法保留 $X_1X_2$ 的信息；填补后的数据会系统性地缺少交互效应，合并结果有偏。(c) 通常不相容：Cox 模型的实质模型不是线性回归的边际；需要专门的事件时间填补方法（如条件生存模型），或用第 14 章的联合模型。原书说「有些重要用途确实要求不相容」，此时论证更多依赖经验与类比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　FCS 与联合模型</div>
<p>比较 FCS 与联合模型的三个维度：假定放在哪里、计算负担、严格论证的范围。为什么 FCS 在复杂多水平结构上没有现成版本？</p>
<details><summary>展开答案</summary>
<div><p>FCS 把假定放在每个单变量条件模型上，计算简单（反复拟合单变量模型 + Gibbs），但严格论证只覆盖条件与联合已知相容的极受限情形（多元高斯、饱和对数线性）；联合模型把假定放在一个联合分布上，计算负担重，但分布严格、可扩展。复杂多水平结构需要每个单变量模型都正确反映层次与交叉随机效应，且这些条件模型要能拼成一个合法的联合分布；这两点都很难，现有修正只覆盖简单成簇问题，因此没有通用版本。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　敏感性分析</div>
<p>说明如何用 MI 做 delta adjustment：在 MAR 填补的基础上，给缺失值的线性预测加上偏移 $\delta$。若 $\delta>0$，你在假设什么方向的 MNAR？如何用多套 $\delta$ 构造敏感性分析图？</p>
<details><summary>展开答案</summary>
<div><p>在填补模型的线性预测上加 $\delta$（或对每类缺失模式加不同的 $\delta$），再抽填补值。$\delta>0$ 表示假定缺失者的结局比 MAR 预测更高（例如病情更重者更可能退出且结局更差，则 $\delta<0$；方向取决于结局的编码）。对一组 $\delta$（如 $-1,-0.5,0,0.5,1$）分别做 MI，画出每个 $\delta$ 下的合并估计与置信区间，形成敏感性分析图；若结论只在 $\delta=0$ 附近成立，说明对 MNAR 敏感。关键是 $\delta$ 要有临床/领域解释，不能随意扫描。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　边界与反例</div>
<p>(a) 若填补模型错误而缺失机制是 MNAR，MI 能否修正？(b) 若实质模型与填补模型相容但填补模型参数估计不稳定，会发生什么？(c) 为什么「m 越大越好」是错的？</p>
<details><summary>展开答案</summary>
<p>(a) 不能。MI 的标准保证假定 MAR 与恰当的填补模型；MNAR 下需要敏感性分析或联合建模，MI 的点估计仍会有偏。(b) 相容性保证渐近性质，但有限样本中参数估计不稳定会使 $B$ 很大、$T$ 很大，区间变宽；若不稳定导致填补值极端，还可能引入非线性偏差。(c) m 增大只降低 $(1+1/m)B$ 中的 $1/m$ 项与 $B$ 的蒙特卡洛误差；若填补模型本身错误或 improper，m 再大也不能修正系统偏差。m 的选择应结合 $\lambda$、计算成本与 $B$ 的稳定性。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　读 R 输出</div>
<p>用本章 R 输出回答：(a) 为什么回归单一填补的点估计与 CC 完全相同？(b) MI 的 SE（0.1590/0.0959）大于 CC 的 SE（0.1380/0.0874），是否说明 MI 更差？(c) `norm.predict` 的 $\lambda=0$ 意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>(a) 因为 $X$ 完整，回归填补的预测值落在 CC 回归线上；对这些点再做 OLS，正规方程的解仍是同一条回归线，故点估计相同。(b) 不是。MI 的 SE 包含填补间方差，而 CC 的 SE 只反映观测者的抽样变异；本例 $\lambda$ 高达 0.71/0.57，MI 诚实地反映了缺失信息很多。评价估计量要看偏倚、方差与覆盖率，不能只看 SE 大小；MI 使用了全部 300 人，长期看效率不应差于 CC，但单次样本中 SE 可以更大。(c) `norm.predict` 的所有填补集相同，$B=0$，所以估计的缺失信息比例为 0；它名义上是 MI，实质上是单一填补，不能提供 MI 的方差修正。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多重填补 | multiple imputation (MI) | 抽 m 套完整数据，分别分析后合并 |
| 实质模型 | substantive model | 完整数据时本会使用的分析模型 |
| 填补模型 | imputation model | 缺失数据在给定观测数据下的条件分布 |
| 相容性 | congeniality | 两个模型可由同一个更上位的模型导出 |
| 不相容 | uncongenial | 两个模型不能由同一个联合模型导出 |
| 任务 | tasks | Rubin 对 MI 步骤的称呼 |
| 填补内方差 | within-imputation variance $\bar U$ | 每套数据分析内部的方差平均 |
| 填补间方差 | between-imputation variance $B$ | 各套估计围绕合并估计的变异 |
| 总方差 | total variance $T$ | $\bar U+(1+1/m)B$ |
| 相对效率 | relative efficiency | $(1+\lambda/m)^{-1}$ |
| 缺失信息比例 | fraction of missing information $\lambda$ | 缺失导致的信息损失比例 |
| 缺失信息比例（校正） | fraction of missing information (fmi) | 有限 m 下的校正估计 |
| proper 填补 | proper imputation | 反映参数与缺失值全部不确定性的抽取 |
| improper 填补 | improper imputation | 遗漏部分不确定性的抽取 |
| 完全条件设定 | fully conditional specification (FCS) | 逐变量单变量模型 + Gibbs |
| 联合模型 | joint modeling | 为所有结局设定联合分布 |
| 潜高斯结构 | latent Gaussian structure | 用潜变量把离散结局联系到高斯 |
| Gibbs 抽样 | Gibbs sampling | 轮流从条件分布抽样的 MCMC |
| 后验预测分布 | posterior predictive distribution | 给定观测数据后缺失值的分布 |
| delta 调整 | delta adjustment | 给填补预测加偏移以模拟 MNAR |
| 数据连锁 | data linkage | 合并不同来源的记录 |

## 易错点

- **把 MI 当成单一填补的重复**：如果每套填补相同（如 `norm.predict`），$B=0$，不是真正的 MI。
- **只报告 m，不报告填补模型**：m 大不代表填补正确；必须说明填补模型、proper 与否、$\lambda$ 与 $B$。
- **把 Rubin 规则当成万能公式**：它假定 proper 填补与相容模型；不相容或 improper 时，$T$ 的解释会变。
- **忽略实质模型与填补模型的相容性**：实质模型含交互/非线性，而填补模型只含主效应/线性，会丢失信息。
- **用均值填补连续变量**：均值填补压平关系、低估方差；本章模拟中截距 2.66、斜率 1.04 就是例子。
- **用回归预测值单一填补并报告其 SE**：点估计可能等于 CC，但 SE 被低估（本章 0.0488 vs 0.0628）。
- **认为 MI 一定比 CC 方差小**：MI 计入填补间方差，单次样本中 SE 可以更大；收益是使用全部个体与正确的不确定性。
- **在 MNAR 下直接用 MAR 的 MI**：MI 的标准保证不覆盖 MNAR；需要 delta 调整或联合建模。
- **把 FCS 当成「没有假定」**：FCS 的每个单变量模型都是假定；严格论证只覆盖相容的受限情形。
- **把 m 设得极大但忽略计算与模型稳定性**：m 的收益递减；更大的 m 不能修正模型错误。

## 原书问题记录

- **章节性质**：第 11 章是第 4 部分的导论，仅约 4 页（印刷 235–238，PDF 260–263），译本 15 块、已译 9/9、对照 9 段。原书只提到 Rubin 的「tasks」与「Rubin 规则」，未展开公式；本讲的三个任务、Rubin 规则、proper/improper 与 R 例子均标为教学补充，不代表原书第 11 章的内容。
- **页码**：译本元信息写「原书第 260–263 页」，这是 PDF 物理页；印刷页为 235–238（偏移 25）。本讲引用印刷页。
- **参考文献疑似有误**：原书第 237 页 Nielsen (2003) 写作 *International Journal of Statistics* **28**, 593–627；该刊名与卷号在常见数据库中不匹配，疑为 *International Statistical Review* 之误。本讲按原书转录，未进一步查证；引用时建议核对原文。
- **公式与表格**：本章没有编号公式或表格；11.A 节的公式 (Rubin 规则) 来自第 12 章与 Rubin (1987)，不是第 11 章原文。
- **未逐页核验的部分**：11.1 节的历史叙述、11.2 节的 FCS/联合模型比较按译本与 PDF 印刷页 235–237 通读；参考文献按 PDF 第 237 页转录。第 12 章的具体公式与第 13、14 章的细节不在本讲范围内。
- **术语**：译本把 congeniality 译为「相容」，把 proper imputation 译为「恰当填补」；本讲用「相容」与「proper/improper」并给出英文，便于对照第 12 章。

## 复习清单

- [ ] 我能说出 MI 的创立者、1977 年手稿与 1987 年著作，以及它从调查数据到生物统计的历史。
- [ ] 我能解释为什么 MI 不只是「计算技术」，概念层面回答什么问题。
- [ ] 我能说明 MI 的主要长处：保留实质模型与估计/方差，用 Rubin 规则合并。
- [ ] 我能区分实质模型与填补模型，并举例说明。
- [ ] 我能定义相容性，并判断一个具体组合是否相容。
- [ ] 我能说明贝叶斯抽取与频率学派评价之间的关系。
- [ ] 我能说出 MI 的三个任务及各自的输入/输出。
- [ ] 我能写出 Rubin 规则：$\bar Q$、$\bar U$、$B$、$T$，并手算一个例子。
- [ ] 我能解释单一填补为什么低估方差，以及 proper 与 improper 的区别。
- [ ] 我能用 `norm.predict` 的 $B=0$ 说明「名义 MI、实质单一填补」。
- [ ] 我能比较 FCS 与联合模型的假定、计算与严格论证范围。
- [ ] 我能说明 FCS 在复杂多水平结构上的局限。
- [ ] 我能说明 MI 如何用于 delta adjustment 敏感性分析。
- [ ] 我能用本章 R 输出的数字说明均值填补的偏差、回归填补的 SE 过小、MI 的方差分解。
- [ ] 我能解释 $\lambda$、fmi 与相对效率的关系，以及为什么 $m=20$ 通常够用。
- [ ] 我知道本章 R 复算是教学构造，不是原书数据；脚本已实际运行，输出为原样粘贴。

> **下一讲**：[第 12 章　多重填补：视角与历史概述](12-multiple-imputation-perspective-history.html) —— 从本讲的「先看一眼」进入 Rubin 规则的完整理论：自由度、proper MI 的正式定义、贝叶斯与频率学理据、相容性的渐近结果，以及 MI 方差分解的来龙去脉。
